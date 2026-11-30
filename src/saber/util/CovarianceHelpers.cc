
/*
 * (C) Copyright 2026 Meteorologisk Institutt
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#include "saber/util/CovarianceHelpers.h"

#include <netcdf.h>

#include <memory>

#include "atlas/array.h"
#include "atlas/util/Earth.h"

#include "eckit/config/Configuration.h"
#include "eckit/exception/Exceptions.h"
#include "eckit/geometry/Point2.h"

#include "oops/mpi/mpi.h"
#include "oops/util/AtlasArrayUtil.h"
#include "oops/util/Logger.h"

namespace {

// TODO(Algo): MIST code duplicated here, should be removed when MIST is integrated in SABER

bool nearlyEqual(const double a, const double b) {
  // Tolerances chosen for comparing distances in meters on a sphere.
  constexpr double absTol = 1e-6;
  constexpr double relTol = 1e-6;
  const double diff       = std::abs(a - b);
  if (diff <= absTol) {
    return true;
  } else {
    return diff <= relTol * std::max(std::fabs(a), std::fabs(b));
  }
}

// One requested impulse, parsed from configuration.
struct DiracRequest {
  double lat;  // degrees, within [-90, 90]
  double lon;  // degrees, within [-180, 360]
  int level;   // 1-based, converted into 0-based index into model levels
  std::string variable;
};

// Search tree over the grid points one task owns. Halo points are excluded, so that
// only one task claims each dirac impulse.
struct OwnedPointSearch {
  atlas::util::IndexKDTree tree;
  // Number of (owned) points inserted into the tree. Note that an atlas KDTree with no
  // points is unbuilt and not queryable, so the size should be checked before access.
  int size = 0;
};

// A grid point as representation of one impulse: distance from requested coordinates,
// which MPI task/index owns it, and its actual coordinates (for diagnostics).
struct DiracPoint {
  double distance;     // to the requested position
  int owner;           // rank owning this grid point
  atlas::idx_t index;  // that point's node index, meaningful only on the owner
  double lon;          // the grid point's coordinates
  double lat;
};

// How the DiracPoint is packed/unpacked into doubles.
constexpr int slotCount    = 5;
constexpr int slotDistance = 0;
constexpr int slotOwner    = 1;
constexpr int slotIndex    = 2;
constexpr int slotLon      = 3;
constexpr int slotLat      = 4;

void pack(const DiracPoint & point, double * record) {
  record[slotDistance] = point.distance;
  record[slotOwner]    = static_cast<double>(point.owner);
  record[slotIndex]    = static_cast<double>(point.index);
  record[slotLon]      = point.lon;
  record[slotLat]      = point.lat;
}

DiracPoint unpack(const double * record) {
  return {record[slotDistance], static_cast<int>(record[slotOwner]),
          static_cast<atlas::idx_t>(record[slotIndex]), record[slotLon], record[slotLat]};
}

std::vector<DiracRequest> parseDiracRequests(const eckit::Configuration & config) {
  if (!config.has("points")) {
    throw eckit::UserError(
        "util::assignDirac: the configuration needs a list of dirac points under the key "
        "'points'",
        Here());
  }
  const std::vector<eckit::LocalConfiguration> entries = config.getSubConfigurations("points");
  if (entries.empty()) {
    throw eckit::UserError(
        "util::assignDirac: the list of dirac points under 'points' is "
        "empty",
        Here());
  }

  std::vector<DiracRequest> requests;
  requests.reserve(entries.size());
  for (int jdir = 0; jdir < entries.size(); ++jdir) {
    const eckit::LocalConfiguration & entry = entries[jdir];
    for (const std::string key : {"lat", "lon", "level", "variable"}) {
      if (!entry.has(key)) {
        throw eckit::UserError(
            "util::assignDirac: point " + std::to_string(jdir) + " has no '" + key + "'", Here());
      }
    }

    const DiracRequest request{entry.getDouble("lat"), entry.getDouble("lon"),
                               entry.getInt("level"), entry.getString("variable")};
    requests.push_back(request);
  }
  return requests;
}

OwnedPointSearch setupOwnedPointSearch(const oops::GeometryData & geom) {
  const atlas::FunctionSpace & functionspace = geom.functionSpace();
  const auto ghostView  = atlas::array::make_view<int, 1>(functionspace.ghost());
  const auto lonlatView = atlas::array::make_view<double, 2>(functionspace.lonlat());

  OwnedPointSearch search;
  for (atlas::idx_t jnode = 0; jnode < functionspace.size(); ++jnode) {
    if (ghostView(jnode) == 0) {
      ++search.size;
    }
  }
  if (search.size == 0) {
    return search;
  }

  search.tree.reserve(search.size);
  for (atlas::idx_t jnode = 0; jnode < functionspace.size(); ++jnode) {
    if (ghostView(jnode) == 0) {
      atlas::PointLonLat gridPoint(lonlatView(jnode, 0), lonlatView(jnode, 1));
      gridPoint.normalise();
      search.tree.insert(gridPoint, jnode);
    }
  }
  search.tree.build();
  return search;
}

DiracPoint locateDiracPoint(const OwnedPointSearch & search, const oops::GeometryData & geom,
                            const DiracRequest & request, const int jdir) {
  const eckit::mpi::Comm & comm = geom.comm();
  const double unreachable      = std::numeric_limits<double>::max();

  atlas::PointLonLat target(request.lon, request.lat);
  target.normalise();

  // Request candidate points for the dirac impulse. We request two nearest owned
  // points so we can detect task-local distance ties. A task owning fewer than
  // two points leaves the remainder as `unreachable`, which will fail distance
  // comparisons and thus not hold the impulse.
  constexpr int candidatesPerTask = 2;
  std::vector<double> mine(candidatesPerTask * slotCount, 0.0);
  for (int jcand = 0; jcand < candidatesPerTask; ++jcand) {
    mine[jcand * slotCount + slotDistance] = unreachable;
  }
  if (search.size > 0) {
    const auto lonlatView = atlas::array::make_view<double, 2>(geom.functionSpace().lonlat());
    const int wanted      = std::min(candidatesPerTask, search.size);
    const auto neighbors  = search.tree.closestPoints(target, wanted);
    for (int jcand = 0; jcand < wanted; ++jcand) {
      const atlas::idx_t index = neighbors[jcand].payload();
      pack({neighbors[jcand].distance(), static_cast<int>(comm.rank()), index, lonlatView(index, 0),
            lonlatView(index, 1)},
           &mine[jcand * slotCount]);
    }
  }

  // Pool candidates across tasks; from here all tasks have the same data.
  std::vector<double> pooled;
  oops::mpi::allGatherv(comm, mine, pooled);

  std::vector<DiracPoint> candidates;
  candidates.reserve(pooled.size() / slotCount);
  for (int jrec = 0; jrec < pooled.size(); jrec += slotCount) {
    if (pooled[jrec + slotDistance] != unreachable) {
      candidates.push_back(unpack(&pooled[jrec]));
    }
  }
  if (candidates.empty()) {
    throw eckit::UserError("util::assignDirac: the geometry owns no points, so impulse " +
                               std::to_string(jdir) + " has nowhere to go",
                           Here());
  }

  // Only the two nearest matter: the first owns the impulse, the second serves to
  // detect equidistant configurations and error. We use owner and index to break the
  // ordering of equal distances, so that every task selects the same pair.
  const auto nearer = [](const DiracPoint & a, const DiracPoint & b) {
    return std::tie(a.distance, a.owner, a.index) < std::tie(b.distance, b.owner, b.index);
  };
  const int needed = std::min(candidatesPerTask, static_cast<int>(candidates.size()));
  std::partial_sort(candidates.begin(), candidates.begin() + needed, candidates.end(), nearer);

  // Error if requested impulse is equidistant to its nearest grid points.
  if (candidates.size() > 1 && nearlyEqual(candidates[0].distance, candidates[1].distance)) {
    const auto to_string_latlon = [](const double lat, const double lon) {
      std::ostringstream text;
      text << "lat " << lat << ", lon " << lon;
      return text.str();
    };

    throw eckit::UserError(
        "util::assignDirac: impulse #" + std::to_string(jdir) + " (" +
            to_string_latlon(request.lat, request.lon) +
            ") is equidistant from the grid points at " +
            to_string_latlon(candidates[0].lat, candidates[0].lon) + " and " +
            to_string_latlon(candidates[1].lat, candidates[1].lon) +
            "; move it off the midpoint, since choosing between them would place the impulse "
            "arbitrarily",
        Here());
  }

  return candidates[0];
}

void applyIndexingDouble(const std::vector<size_t> & indexes,
                         std::vector<double> & vec) {
  std::vector<double> sorted(indexes.size(), 0.0);
  std::transform(indexes.cbegin(), indexes.cend(), sorted.begin(),
                 [&](const size_t index){return vec[index];});
  vec = sorted;
}

void applyIndexingSizet(const std::vector<size_t> & indexes,
                        std::vector<size_t> & vec) {
  std::vector<size_t> sorted(indexes.size(), 0.0);
  std::transform(indexes.cbegin(), indexes.cend(), sorted.begin(),
                 [&](const size_t index){return vec[index];});
  vec = sorted;
}

}  // namespace

namespace util {

// -----------------------------------------------------------------------------

void assignDirac(const oops::GeometryData & geomData,
                 oops::FieldSet4D & fset4d,
                 const eckit::LocalConfiguration & mistDiracConf) {
  oops::Log::trace() << "util::assignDirac starting" << std::endl;

  // Get Dirac configurations
  std::vector<eckit::LocalConfiguration> mistDiracItems;
  if (util::isVector(mistDiracConf)) {
    // 4D configuration
    mistDiracItems = mistDiracConf.getSubConfigurations();
  } else {
    // 3D configuration
    eckit::LocalConfiguration mistDiracItem;
    mistDiracItem.set("date", fset4d[0].validTime().toString());
    mistDiracItems.push_back(mistDiracItem);
  }

  // Loop over dates
  for (const auto & mistDiracItem : mistDiracItems) {
    // Get date
    const util::DateTime diracDateTime(mistDiracItem.getString("date"));

    // Find corresponding time-slot in fset4d
    size_t jj = 0;
    while (fset4d[jj].validTime() != diracDateTime) {
      ++jj;
      if (jj == fset4d.size()) {
        break;
      }
    }

    if (jj < fset4d.size()) {
      // TODO(Algo): the code inside this loop over time-slot is duplicated from mist

      // Get Dirac request
      const std::vector<DiracRequest> requests = parseDiracRequests(mistDiracItem);

      // Check coordinates, levels, and variables are all valid.
      for (int jdir = 0; jdir < requests.size(); ++jdir) {
        const DiracRequest & request = requests[jdir];

        // Gross range checks on lat, lon
        if (request.lat < -90.0 || request.lat > 90.0) {
          throw eckit::UserError("util::assignDirac: impulse " + std::to_string(jdir) +
                                 " has a latitude outside [-90, 90]", Here());
        }
        if (request.lon < -180.0 || request.lon > 360.0) {
          throw eckit::UserError("util::assignDirac: impulse " + std::to_string(jdir) +
                                 " has a lonoutside [-180, 360]", Here());
        }
        // Check variable exists in fields, and check variable contains level
        if (!fset4d[jj].has(request.variable)) {
          throw eckit::UserError(
            "util::assignDirac: impulse " + std::to_string(jdir) +
            " names a variable that is not in the input field: " + request.variable, Here());
        }
        const int nb_levels = fset4d[jj][request.variable].shape(1);
        // Dirac levels in configuration are 1-based
        if (request.level < 1 || request.level > nb_levels) {
          throw eckit::UserError("util::assignDirac: impulse " + std::to_string(jdir) +
                                 " asks for level " + std::to_string(request.level) + " of " +
                                 request.variable + ", which has " + std::to_string(nb_levels) +
                                 " (dirac levels are 1-based)", Here());
        }
      }

      // Map each requested impulse to a grid point.
      const eckit::mpi::Comm & comm   = geomData.comm();
      const OwnedPointSearch search   = setupOwnedPointSearch(geomData);
      std::vector<DiracPoint> points;
      points.reserve(requests.size());
      for (int jdir = 0; jdir < requests.size(); ++jdir) {
        points.push_back(locateDiracPoint(search, geomData, requests[jdir], jdir));
      }

      // Assign dirac impulse values.
      fset4d[jj].zero();
      for (int jdir = 0; jdir < requests.size(); ++jdir) {
        const DiracRequest & request = requests[jdir];
        const DiracPoint & point     = points[jdir];
        atlas::Field & field         = fset4d[jj][request.variable];

        if (comm.rank() == point.owner) {
          auto view = atlas::array::make_view<double, 2>(field);
          view(point.index, static_cast<atlas::idx_t>(request.level - 1)) = 1.0;
        }
        field.set_dirty(true);

        oops::Log::info() << "util::assignDirac: impulse #" << jdir << " of " << request.variable
                          << " placed at lon " << point.lon << ", lat " << point.lat << ", level "
                          << request.level << std::endl;
      }
    }
  }

  oops::Log::trace() << "util::assignDirac done" << std::endl;
}

// -----------------------------------------------------------------------------

}  // namespace util
