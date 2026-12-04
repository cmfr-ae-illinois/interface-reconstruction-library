// This file is part of the Interface Reconstruction Library (IRL),
// a library for interface reconstruction and computational geometry operations.
//
// Copyright (C) 2026 Fabien Evrard <fa.evrard@gmail.com>
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#ifndef EXAMPLES_AMREX_ADVECTOR_RECONSTRUCTION_VF_H_
#define EXAMPLES_AMREX_ADVECTOR_RECONSTRUCTION_VF_H_

#include <cmath>
#include "irl/amrex/sepunion_multifab.h"

#include "examples/amrex_advector/reconstruction_lvira.h"
#include "examples/amrex_advector/reconstruction_plicnet.h"

using namespace amrex;

struct VF {
  static void GetReconstruction(
      SepUnionMultiFab& interface, SepUnionMultiFab& interface_with_ghost,
      const MultiFab& moments, const Geometry& geom,
      std::vector<InterfaceScalarField>* scalar_fields = nullptr,
      Real* reconstruction_loop_time = nullptr) {
    // PLICNet::GetReconstruction(interface, interface_with_ghost, moments,
    // geom);
    LVIRA::GetReconstruction(interface, interface_with_ghost, moments, geom,
                             nullptr, reconstruction_loop_time);

    // geometric params for plic fallback
    constexpr Real curvature_limit = 4.0;
    constexpr Real datum_limit = 2.0;

    // Now compute Jibben's reconstruction
    const auto dx = geom.CellSizeArray();
    const auto dx_avg = std::cbrt(dx[0] * dx[1] * dx[2]);
    const auto problo = geom.ProbLoArray();

    ReconstructionLoopTimer loop_timer(reconstruction_loop_time);
    loop_timer.start();
    for (MFIter mfi(interface, TilingIfNotGPU()); mfi.isValid(); ++mfi) {
      Array4<IRL::SeparatorUnion> interface_array = interface.array(mfi);
      Array4<IRL::SeparatorUnion const> interface_with_ghost_array =
          interface_with_ghost.const_array(mfi);
      Array4<Real const> moments_array = moments.const_array(mfi);
      const Box& bx = mfi.tilebox();

      amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) {
        // Compute cell volume fraction
        const double vfrac = moments_array(i, j, k, comp_vf);
        // Skip cell if vfrac ~0 or vfrac~1
        if (vfrac < IRL::global_constants::VF_LOW) {
          interface_array(i, j, k) = IRL::Paraboloid::createAlwaysBelow();
          return;
        } else if (vfrac > IRL::global_constants::VF_HIGH) {
          interface_array(i, j, k) = IRL::Paraboloid::createAlwaysAbove();
          return;
        }

        // Fill in Jibben neighborhood
        IRL::JibbenNeighborhood neighborhood;
        const int nlayers = 1;
        const int nstencil =
            (1 + 2 * nlayers) * (1 + 2 * nlayers) * (1 + 2 * nlayers);
        neighborhood.reserve(nstencil);
        neighborhood.setDelta(2.5 * dx_avg);
        neighborhood.emptyNeighborhood();
        int count = 0;
        bool has_center = false;
        for (int kk = k - nlayers; kk <= k + nlayers; ++kk) {
          for (int jj = j - nlayers; jj <= j + nlayers; ++jj) {
            for (int ii = i - nlayers; ii <= i + nlayers; ++ii) {
              const double vfrac_local = moments_array(ii, jj, kk, comp_vf);
              if (vfrac_local < IRL::global_constants::VF_LOW ||
                  vfrac_local > IRL::global_constants::VF_HIGH) {
                continue;
              }
              const double xx = problo[0] + ii * dx[0];
              const double yy = problo[1] + jj * dx[1];
              const double zz = problo[2] + kk * dx[2];
              const auto cell = IRL::RectangularCuboid::fromBoundingPts(
                  IRL::Pt(xx, yy, zz),
                  IRL::Pt(xx + dx[0], yy + dx[1], zz + dx[2]));
              const auto planar_separator = IRL::PlanarSeparator::fromOnePlane(
                  interface_with_ghost_array(ii, jj, kk).getPlane());
              const auto polygon =
                  IRL::getPlanePolygonFromReconstruction<IRL::Polygon>(
                      cell, planar_separator, planar_separator[0]);
              if (polygon.getNumberOfVertices() > 0) {
                constexpr double limit_vfrac = 0.05;
                double vf_weight = 1.0;
                if (vfrac_local < limit_vfrac) {
                  vf_weight =
                      0.5 - 0.5 * std::cos(M_PI * vfrac_local / limit_vfrac);
                } else if (vfrac_local > 1.0 - limit_vfrac) {
                  vf_weight = 0.5 - 0.5 * std::cos(M_PI * (1.0 - vfrac_local) /
                                                   limit_vfrac);
                }
                // vf_weight = 1.0;
                neighborhood.addMember(polygon, vf_weight);
                if (i == ii && j == jj && k == kk) {
                  neighborhood.setCenterOfStencil(count);
                  has_center = true;
                }
                count++;
              }
            }
          }
        }
        // Localization requires a valid central polygon
        if (!has_center || count < 6) return;
        neighborhood.localize();
        // Reconstruct interface with Jibben and store result in
        // interface_array
        IRL::Jibben_3D jibben(&neighborhood);
        auto paraboloid = jibben.solve(&neighborhood);

        // Construct local cell
        const double x = problo[0] + i * dx[0];
        const double y = problo[1] + j * dx[1];
        const double z = problo[2] + k * dx[2];
        const IRL::Pt lower_cell_pt(x, y, z);
        const IRL::Pt upper_cell_pt(x + dx[0], y + dx[1], z + dx[2]);
        const IRL::Pt cell_center = 0.5 * (lower_cell_pt + upper_cell_pt);
        const auto cell = IRL::RectangularCuboid::fromBoundingPts(
            lower_cell_pt, upper_cell_pt);
        const double distance_to_datum =
            IRL::magnitude(paraboloid.getDatum() - cell_center);
        const double max_curvature =
            std::max(std::fabs(paraboloid.getAlignedParaboloid().a()),
                     std::fabs(paraboloid.getAlignedParaboloid().b()));

        // checks for plic fallback
        const bool unsafe_fit = !jibben.isFullRank() ||
                                !std::isfinite(distance_to_datum) ||
                                !std::isfinite(max_curvature) ||
                                distance_to_datum > datum_limit * dx_avg ||
                                max_curvature * dx_avg > curvature_limit;
        if (unsafe_fit) return;

        // Match a temporary candidate so failure leaves the LVIRA PLIC intact.
        IRL::SeparatorUnion candidate;
        candidate = paraboloid;
        constexpr double match_tolerance = 1.0e-14;
        IRL::setDistanceToMatchVolumeFraction(cell, vfrac, &candidate,
                                              match_tolerance);
        const double matched_vf =
            IRL::getVolumeMoments<IRL::Volume>(cell, candidate) /
            cell.calculateVolume();
        const bool match_failed = !std::isfinite(matched_vf) ||
                                  std::abs(matched_vf - vfrac) > 5.0e-14;
        if (match_failed) return;
        interface_array(i, j, k) = candidate;
      });
    }  // end mfi
    loop_timer.stop();

    // This copies the interface, update ghosts, and shifts datums across
    // periodic boundaries
    interface_with_ghost.LocalCopy(interface, 0, 0, interface.nComp(),
                                   interface.nGrowVect());
    interface_with_ghost.FillBoundaryWithPeriodicShift(geom);
  }
};

#endif  // EXAMPLES_AMREX_ADVECTOR_RECONSTRUCTION_VF_H_
