// This file is part of the Interface Reconstruction Library (IRL),
// a library for interface reconstruction and computational geometry operations.
//
// Copyright (C) 2019 Robert Chiodi <robert.chiodi@gmail.com>
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include "irl/c_interface/interface_reconstruction_methods/c_reconstruction_interface.h"
#include <cassert>

extern "C" {

void c_HF3D_LVIRA_Normal_Variant(const double* a_vfrac, int* Nx_in, int* Ny_in,
                                 int* Nz_in, double* a_normal) {
  assert(a_vfrac != nullptr);
  assert(Nx_in != nullptr);
  assert(Ny_in != nullptr);
  assert(Nz_in != nullptr);
  assert(a_normal != nullptr);
  int Nx = *Nx_in;
  int Ny = *Ny_in;
  int Nz = *Nz_in;
  // Lambda
  // Populate a stencil from the 7x7x7 Fortran array
  auto populateStencil = [&](auto& vfrac) {
    const int nx = static_cast<int>(vfrac.size());
    const int ny = static_cast<int>(vfrac[0].size());
    const int nz = static_cast<int>(vfrac[0][0].size());

    assert(nx == *Nx_in);
    assert(ny == *Ny_in);
    assert(nz == *Nz_in);

    for (int i = 0; i < nx; ++i) {
      for (int j = 0; j < ny; ++j) {
        for (int k = 0; k < nz; ++k) {
          const int fi = i;
          const int fj = j;
          const int fk = k;
          // Fortran column-major indexing (7x7x7)
          vfrac[i][j][k] = a_vfrac[fi + 7 * (fj + 7 * fk)];
        }
      }
    }
  };

  // Cases
  IRL::Normal normal;
  if (Nx == 7 && Ny == 7 && Nz == 7) {
    std::array<std::array<std::array<double, 7>, 7>, 7> vfrac{};
    populateStencil(vfrac);
    IRL::HeightFunctions_3D<7, 7, 7, IRL::SeparatorVariant> hf;
    normal = hf.lvira_normal(vfrac);
  } else if (Nx == 6 && Ny == 6 && Nz == 7) {
    std::array<std::array<std::array<double, 7>, 6>, 6> vfrac{};
    populateStencil(vfrac);
    IRL::HeightFunctions_3D<6, 6, 7, IRL::SeparatorVariant> hf;
    normal = hf.lvira_normal(vfrac);
  } else if (Nx == 6 && Ny == 7 && Nz == 6) {
    std::array<std::array<std::array<double, 6>, 7>, 6> vfrac{};
    populateStencil(vfrac);
    IRL::HeightFunctions_3D<6, 7, 6, IRL::SeparatorVariant> hf;
    normal = hf.lvira_normal(vfrac);
  } else if (Nx == 7 && Ny == 6 && Nz == 6) {
    std::array<std::array<std::array<double, 6>, 6>, 7> vfrac{};
    populateStencil(vfrac);
    IRL::HeightFunctions_3D<7, 6, 6, IRL::SeparatorVariant> hf;
    normal = hf.lvira_normal(vfrac);
  } else if (Nx == 6 && Ny == 7 && Nz == 7) {
    std::array<std::array<std::array<double, 7>, 7>, 6> vfrac{};
    populateStencil(vfrac);
    IRL::HeightFunctions_3D<6, 7, 7, IRL::SeparatorVariant> hf;
    normal = hf.lvira_normal(vfrac);
  } else if (Nx == 7 && Ny == 6 && Nz == 7) {
    std::array<std::array<std::array<double, 7>, 6>, 7> vfrac{};
    populateStencil(vfrac);
    IRL::HeightFunctions_3D<7, 6, 7, IRL::SeparatorVariant> hf;
    normal = hf.lvira_normal(vfrac);
  } else if (Nx == 7 && Ny == 7 && Nz == 6) {
    std::array<std::array<std::array<double, 6>, 7>, 7> vfrac{};
    populateStencil(vfrac);
    IRL::HeightFunctions_3D<7, 7, 6, IRL::SeparatorVariant> hf;
    normal = hf.lvira_normal(vfrac);
  } else {
    std::cout << "Unsupported grid dimensions: " << Nx << "x" << Ny << "x" << Nz
              << std::endl;
    normal = IRL::Normal(0.0, 0.0, 0.0);
  }
  for (IRL::UnsignedIndex_t n = 0; n < 3; ++n) {
    *(a_normal + n) = normal[n];
  }
}

void c_reconstructHF3D_Variant(const double* a_vfrac, const double* a_center,
                               const double* a_dx, int* Nx, int* Ny, int* Nz,
                               c_SeparatorVariant* a_separator, int* a_status) {
  assert(a_vfrac != nullptr);
  assert(a_center != nullptr);
  assert(a_dx != nullptr);
  assert(Nx != nullptr);
  assert(Ny != nullptr);
  assert(Nz != nullptr);
  assert(a_separator != nullptr);
  assert(a_separator->obj_ptr != nullptr);
  assert(a_status != nullptr);

  // Lambda
  // Populate a stencil from the 7x7x7 Fortran array
  auto populateStencil = [&](auto& vfrac) {
    const int nx = static_cast<int>(vfrac.size());
    const int ny = static_cast<int>(vfrac[0].size());
    const int nz = static_cast<int>(vfrac[0][0].size());

    for (int i = 0; i < nx; ++i) {
      for (int j = 0; j < ny; ++j) {
        for (int k = 0; k < nz; ++k) {
          vfrac[i][j][k] = a_vfrac[i + 7 * (j + 7 * k)];
        }
      }
    }
  };

  // Simple Stuff
  // Construct stencil center
  const IRL::Pt center(a_center[0], a_center[1], a_center[2]);

  // Reconstruction status
  IRL::HeightFunctionStatus status = IRL::HeightFunctionStatus::NOT_SOLVED;

  // Here we need to template match
  if (*Nx == 7 && *Ny == 7 && *Nz == 7) {
    std::array<std::array<std::array<double, 7>, 7>, 7> vfrac{};
    populateStencil(vfrac);
    *a_separator->obj_ptr = IRL::reconstructionWithHeightFunctions3D<7, 7, 7>(
        vfrac, center, *a_dx, &status);
  } else if (*Nx == 6 && *Ny == 6 && *Nz == 7) {
    std::array<std::array<std::array<double, 7>, 6>, 6> vfrac{};
    populateStencil(vfrac);
    *a_separator->obj_ptr = IRL::reconstructionWithHeightFunctions3D<6, 6, 7>(
        vfrac, center, *a_dx, &status);
  } else if (*Nx == 6 && *Ny == 7 && *Nz == 6) {
    std::array<std::array<std::array<double, 6>, 7>, 6> vfrac{};
    populateStencil(vfrac);
    *a_separator->obj_ptr = IRL::reconstructionWithHeightFunctions3D<6, 7, 6>(
        vfrac, center, *a_dx, &status);
  } else if (*Nx == 7 && *Ny == 6 && *Nz == 6) {
    std::array<std::array<std::array<double, 6>, 6>, 7> vfrac{};
    populateStencil(vfrac);
    *a_separator->obj_ptr = IRL::reconstructionWithHeightFunctions3D<7, 6, 6>(
        vfrac, center, *a_dx, &status);
  } else if (*Nx == 6 && *Ny == 7 && *Nz == 7) {
    std::array<std::array<std::array<double, 7>, 7>, 6> vfrac{};
    populateStencil(vfrac);
    *a_separator->obj_ptr = IRL::reconstructionWithHeightFunctions3D<6, 7, 7>(
        vfrac, center, *a_dx, &status);
  } else if (*Nx == 7 && *Ny == 6 && *Nz == 7) {
    std::array<std::array<std::array<double, 7>, 6>, 7> vfrac{};
    populateStencil(vfrac);
    *a_separator->obj_ptr = IRL::reconstructionWithHeightFunctions3D<7, 6, 7>(
        vfrac, center, *a_dx, &status);
  } else if (*Nx == 7 && *Ny == 7 && *Nz == 6) {
    std::array<std::array<std::array<double, 6>, 7>, 7> vfrac{};
    populateStencil(vfrac);
    *a_separator->obj_ptr = IRL::reconstructionWithHeightFunctions3D<7, 7, 6>(
        vfrac, center, *a_dx, &status);
  } else {
    std::cout << "Unsupported grid dimensions: " << *Nx << "x" << *Ny << "x"
              << *Nz << std::endl;
  }
  *a_status = static_cast<int>(status);
}

void c_reconstructPU3D_RectCub_Variant(
    const c_PUNeigh_RectCub* a_pu_neighborhood, const double* a_delta,
    const double* a_dx, c_SeparatorVariant* a_separator) {
  assert(a_pu_neighborhood != nullptr);
  assert(a_pu_neighborhood->obj_ptr != nullptr);
  assert(a_separator != nullptr);
  assert(a_separator->obj_ptr != nullptr);
  *a_separator->obj_ptr = IRL::reconstructionWithPU3D<IRL::RectangularCuboid>(
      *a_pu_neighborhood->obj_ptr, *a_delta, *a_dx);
}

void c_reconstructJibbenSq3D_Variant(const c_JibbenNeigh* a_jibben_neighborhood,
                                     c_SeparatorVariant* a_separator) {
  assert(a_jibben_neighborhood != nullptr);
  assert(a_jibben_neighborhood->obj_ptr != nullptr);
  assert(a_separator != nullptr);
  assert(a_separator->obj_ptr != nullptr);
  *a_separator->obj_ptr =
      reconstructionWithJibbenSq3D(*a_jibben_neighborhood->obj_ptr);
}

void c_reconstructJibben3D_Parab(const c_JibbenNeigh* a_jibben_neighborhood,
                                 c_Paraboloid* a_separator) {
  assert(a_jibben_neighborhood != nullptr);
  assert(a_jibben_neighborhood->obj_ptr != nullptr);
  assert(a_separator != nullptr);
  assert(a_separator->obj_ptr != nullptr);
  *a_separator->obj_ptr =
      reconstructionWithJibben3D(*a_jibben_neighborhood->obj_ptr);
}

void c_reconstructJibben3D_Variant(const c_JibbenNeigh* a_jibben_neighborhood,
                                   c_SeparatorVariant* a_separator) {
  assert(a_jibben_neighborhood != nullptr);
  assert(a_jibben_neighborhood->obj_ptr != nullptr);
  assert(a_separator != nullptr);
  assert(a_separator->obj_ptr != nullptr);
  *a_separator->obj_ptr =
      reconstructionWithJibben3D(*a_jibben_neighborhood->obj_ptr);
}

void c_reconstructJibben3D_Union_raw(const c_JibbenNeigh* a_jibben_neighborhood,
                                     IRL::SeparatorUnion& a_separator) {
  assert(a_jibben_neighborhood != nullptr);
  assert(a_jibben_neighborhood->obj_ptr != nullptr);
  a_separator = reconstructionWithJibben3D(*a_jibben_neighborhood->obj_ptr);
}

void c_reconstructELVIRA2D(const c_ELVIRANeigh* a_elvira_neighborhood,
                           c_PlanarSep* a_separator) {
  assert(a_elvira_neighborhood != nullptr);
  assert(a_elvira_neighborhood->obj_ptr != nullptr);
  assert(a_separator != nullptr);
  assert(a_separator->obj_ptr != nullptr);
  *a_separator->obj_ptr =
      reconstructionWithELVIRA2D(*a_elvira_neighborhood->obj_ptr);
}

void c_reconstructELVIRA3D_Sep(const c_ELVIRANeigh* a_elvira_neighborhood,
                               c_PlanarSep* a_separator) {
  assert(a_elvira_neighborhood != nullptr);
  assert(a_elvira_neighborhood->obj_ptr != nullptr);
  assert(a_separator != nullptr);
  assert(a_separator->obj_ptr != nullptr);
  *a_separator->obj_ptr =
      reconstructionWithELVIRA3D(*a_elvira_neighborhood->obj_ptr);
}

void c_reconstructELVIRA3D_Variant(const c_ELVIRANeigh* a_elvira_neighborhood,
                                   c_SeparatorVariant* a_separator) {
  assert(a_elvira_neighborhood != nullptr);
  assert(a_elvira_neighborhood->obj_ptr != nullptr);
  assert(a_separator != nullptr);
  assert(a_separator->obj_ptr != nullptr);
  *a_separator->obj_ptr =
      reconstructionWithELVIRA3D(*a_elvira_neighborhood->obj_ptr);
}

void c_reconstructMOF2D_RectCub(const c_RectCub* a_cell,
                                const c_SepVM* a_separated_volume_moments,
                                c_PlanarSep* a_separator) {
  assert(a_cell != nullptr);
  assert(a_cell->obj_ptr != nullptr);
  assert(a_separated_volume_moments != nullptr);
  assert(a_separated_volume_moments->obj_ptr != nullptr);
  assert(a_separator != nullptr);
  assert(a_separator->obj_ptr != nullptr);
  *a_separator->obj_ptr = reconstructionWithMOF2D(
      *a_cell->obj_ptr, *a_separated_volume_moments->obj_ptr);
}

void c_reconstructMOF3D_RectCub_Sep(const c_RectCub* a_cell,
                                    const c_SepVM* a_separated_volume_moments,
                                    c_PlanarSep* a_separator) {
  assert(a_cell != nullptr);
  assert(a_cell->obj_ptr != nullptr);
  assert(a_separated_volume_moments != nullptr);
  assert(a_separated_volume_moments->obj_ptr != nullptr);
  assert(a_separator != nullptr);
  assert(a_separator->obj_ptr != nullptr);
  *a_separator->obj_ptr = reconstructionWithMOF3D(
      *a_cell->obj_ptr, *a_separated_volume_moments->obj_ptr);
}

void c_reconstructMOF3D_RectCub_Variant(
    const c_RectCub* a_cell, const c_SepVM* a_separated_volume_moments,
    c_SeparatorVariant* a_separator) {
  assert(a_cell != nullptr);
  assert(a_cell->obj_ptr != nullptr);
  assert(a_separated_volume_moments != nullptr);
  assert(a_separated_volume_moments->obj_ptr != nullptr);
  assert(a_separator != nullptr);
  assert(a_separator->obj_ptr != nullptr);
  *a_separator->obj_ptr = reconstructionWithMOF3D(
      *a_cell->obj_ptr, *a_separated_volume_moments->obj_ptr);
}

void c_reconstructMOF2D_GW_RectCub(const c_RectCub* a_cell,
                                   const c_SepVM* a_separated_volume_moments,
                                   const double* a_internal_weight,
                                   const double* a_external_weight,
                                   c_PlanarSep* a_separator) {
  assert(a_cell != nullptr);
  assert(a_cell->obj_ptr != nullptr);
  assert(a_separated_volume_moments != nullptr);
  assert(a_separated_volume_moments->obj_ptr != nullptr);
  assert(a_separator != nullptr);
  assert(a_separator->obj_ptr != nullptr);
  *a_separator->obj_ptr = reconstructionWithMOF2D(
      *a_cell->obj_ptr, *a_separated_volume_moments->obj_ptr,
      *a_internal_weight, *a_external_weight);
}

void c_reconstructMOF3D_GW_RectCub(const c_RectCub* a_cell,
                                   const c_SepVM* a_separated_volume_moments,
                                   const double* a_internal_weight,
                                   const double* a_external_weight,
                                   c_PlanarSep* a_separator) {
  assert(a_cell != nullptr);
  assert(a_cell->obj_ptr != nullptr);
  assert(a_separated_volume_moments != nullptr);
  assert(a_separated_volume_moments->obj_ptr != nullptr);
  assert(a_separator != nullptr);
  assert(a_separator->obj_ptr != nullptr);
  *a_separator->obj_ptr = reconstructionWithMOF3D(
      *a_cell->obj_ptr, *a_separated_volume_moments->obj_ptr,
      *a_internal_weight, *a_external_weight);
}

void c_reconstructMOF3D_Hex(const c_Hex* a_cell,
                            const c_SepVM* a_separated_volume_moments,
                            c_PlanarSep* a_separator) {
  assert(a_cell != nullptr);
  assert(a_cell->obj_ptr != nullptr);
  assert(a_separated_volume_moments != nullptr);
  assert(a_separated_volume_moments->obj_ptr != nullptr);
  assert(a_separator != nullptr);
  assert(a_separator->obj_ptr != nullptr);
  *a_separator->obj_ptr = reconstructionWithMOF3D(
      *a_cell->obj_ptr, *a_separated_volume_moments->obj_ptr);
}

void c_reconstructMOF3D_GW_Hex(const c_Hex* a_cell,
                               const c_SepVM* a_separated_volume_moments,
                               const double* a_internal_weight,
                               const double* a_external_weight,
                               c_PlanarSep* a_separator) {
  assert(a_cell != nullptr);
  assert(a_cell->obj_ptr != nullptr);
  assert(a_separated_volume_moments != nullptr);
  assert(a_separated_volume_moments->obj_ptr != nullptr);
  assert(a_separator != nullptr);
  assert(a_separator->obj_ptr != nullptr);
  *a_separator->obj_ptr = reconstructionWithMOF3D(
      *a_cell->obj_ptr, *a_separated_volume_moments->obj_ptr,
      *a_internal_weight, *a_external_weight);
}

void c_reconstructMOF2D_Tri(const c_Tri* a_cell,
                            const c_SepVM* a_separated_volume_moments,
                            c_PlanarSep* a_separator) {
  assert(a_cell != nullptr);
  assert(a_cell->obj_ptr != nullptr);
  assert(a_separated_volume_moments != nullptr);
  assert(a_separated_volume_moments->obj_ptr != nullptr);
  assert(a_separator != nullptr);
  assert(a_separator->obj_ptr != nullptr);
  *a_separator->obj_ptr = reconstructionWithMOF2D(
      *a_cell->obj_ptr, *a_separated_volume_moments->obj_ptr);
}

void c_reconstructMOF2D_GW_Tri(const c_Tri* a_cell,
                               const c_SepVM* a_separated_volume_moments,
                               const double* a_internal_weight,
                               const double* a_external_weight,
                               c_PlanarSep* a_separator) {
  assert(a_cell != nullptr);
  assert(a_cell->obj_ptr != nullptr);
  assert(a_separated_volume_moments != nullptr);
  assert(a_separated_volume_moments->obj_ptr != nullptr);
  assert(a_separator != nullptr);
  assert(a_separator->obj_ptr != nullptr);
  *a_separator->obj_ptr = reconstructionWithMOF2D(
      *a_cell->obj_ptr, *a_separated_volume_moments->obj_ptr,
      *a_internal_weight, *a_external_weight);
}

void c_reconstructMOF3D_Tet(const c_Tet* a_cell,
                            const c_SepVM* a_separated_volume_moments,
                            c_PlanarSep* a_separator) {
  assert(a_cell != nullptr);
  assert(a_cell->obj_ptr != nullptr);
  assert(a_separated_volume_moments != nullptr);
  assert(a_separated_volume_moments->obj_ptr != nullptr);
  assert(a_separator != nullptr);
  assert(a_separator->obj_ptr != nullptr);
  *a_separator->obj_ptr = reconstructionWithMOF3D(
      *a_cell->obj_ptr, *a_separated_volume_moments->obj_ptr);
}

void c_reconstructMOF3D_GW_Tet(const c_Tet* a_cell,
                               const c_SepVM* a_separated_volume_moments,
                               const double* a_internal_weight,
                               const double* a_external_weight,
                               c_PlanarSep* a_separator) {
  assert(a_cell != nullptr);
  assert(a_cell->obj_ptr != nullptr);
  assert(a_separated_volume_moments != nullptr);
  assert(a_separated_volume_moments->obj_ptr != nullptr);
  assert(a_separator != nullptr);
  assert(a_separator->obj_ptr != nullptr);
  *a_separator->obj_ptr = reconstructionWithMOF3D(
      *a_cell->obj_ptr, *a_separated_volume_moments->obj_ptr,
      *a_internal_weight, *a_external_weight);
}

void c_reconstructAdvectedNormals_RectCub_Sep(
    const c_ListVM_VMAN* a_volume_moments_list,
    const c_R2PNeigh_RectCub* a_neighborhood,
    const double* a_two_plane_threshold, c_PlanarSep* a_separator) {
  assert(a_volume_moments_list != nullptr);
  assert(a_volume_moments_list->obj_ptr != nullptr);
  assert(a_neighborhood != nullptr);
  assert(a_neighborhood->obj_ptr != nullptr);
  assert(a_separator != nullptr);
  assert(a_separator->obj_ptr != nullptr);
  (*a_separator->obj_ptr) = IRL::reconstructionWithAdvectedNormals(
      *a_volume_moments_list->obj_ptr, *a_neighborhood->obj_ptr,
      *a_two_plane_threshold);
}

void c_reconstructAdvectedNormals_RectCub_Variant(
    const c_ListVM_VMAN* a_volume_moments_list,
    const c_R2PNeigh_RectCub* a_neighborhood,
    const double* a_two_plane_threshold, c_SeparatorVariant* a_separator) {
  assert(a_volume_moments_list != nullptr);
  assert(a_volume_moments_list->obj_ptr != nullptr);
  assert(a_neighborhood != nullptr);
  assert(a_neighborhood->obj_ptr != nullptr);
  assert(a_separator != nullptr);
  assert(a_separator->obj_ptr != nullptr);
  (*a_separator->obj_ptr) = IRL::reconstructionWithAdvectedNormals(
      *a_volume_moments_list->obj_ptr, *a_neighborhood->obj_ptr,
      *a_two_plane_threshold);
}

void c_reconstructAdvectedNormalsDbg_RectCub(
    const c_ListVM_VMAN* a_volume_moments_list,
    const c_R2PNeigh_RectCub* a_neighborhood,
    const double* a_two_plane_threshold, c_PlanarSep* a_separator) {
  assert(a_volume_moments_list != nullptr);
  assert(a_volume_moments_list->obj_ptr != nullptr);
  assert(a_neighborhood != nullptr);
  assert(a_neighborhood->obj_ptr != nullptr);
  assert(a_separator != nullptr);
  assert(a_separator->obj_ptr != nullptr);
  (*a_separator->obj_ptr) = IRL::reconstructionWithAdvectedNormalsDebug(
      *a_volume_moments_list->obj_ptr, *a_neighborhood->obj_ptr,
      *a_two_plane_threshold);
}

void c_reconstructR2P2D_RectCub(const c_R2PNeigh_RectCub* a_neighborhood,
                                c_PlanarSep* a_separator) {
  assert(a_neighborhood != nullptr);
  assert(a_neighborhood->obj_ptr != nullptr);
  assert(a_separator != nullptr);
  assert(a_separator->obj_ptr != nullptr);
  (*a_separator->obj_ptr) = IRL::reconstructionWithR2P2D(
      *a_neighborhood->obj_ptr, *a_separator->obj_ptr);
}

void c_reconstructR2P3D_RectCub_Sep(const c_R2PNeigh_RectCub* a_neighborhood,
                                    c_PlanarSep* a_separator) {
  assert(a_neighborhood != nullptr);
  assert(a_neighborhood->obj_ptr != nullptr);
  assert(a_separator != nullptr);
  assert(a_separator->obj_ptr != nullptr);
  (*a_separator->obj_ptr) = IRL::reconstructionWithR2P3D(
      *a_neighborhood->obj_ptr, *a_separator->obj_ptr);
}

void c_reconstructR2P3D_RectCub_Variant(
    const c_R2PNeigh_RectCub* a_neighborhood, c_SeparatorVariant* a_separator) {
  assert(a_neighborhood != nullptr);
  assert(a_neighborhood->obj_ptr != nullptr);
  assert(a_separator != nullptr);
  assert(a_separator->obj_ptr != nullptr);
  if (IRL::PlanarSeparator* separator_guess =
          std::get_if<IRL::PlanarSeparator>(a_separator->obj_ptr)) {
    (*a_separator->obj_ptr) = IRL::reconstructionWithR2P3D(
        *a_neighborhood->obj_ptr, *separator_guess);
  } else {
    throw std::runtime_error(
        "When R2P3D is provided with a guess of the SeparatorVariant type, "
        "this active type needs to be PlanarSeparator");
  }
}

void c_reconstructR2P3DwWeights_RectCub(
    const c_R2PNeigh_RectCub* a_neighborhood, c_PlanarSep* a_separator,
    const c_R2PWeighting* a_r2p_weighting) {
  assert(a_neighborhood != nullptr);
  assert(a_neighborhood->obj_ptr != nullptr);
  assert(a_separator != nullptr);
  assert(a_separator->obj_ptr != nullptr);
  assert(a_r2p_weighting != nullptr);
  assert(a_r2p_weighting->obj_ptr != nullptr);
  (*a_separator->obj_ptr) = IRL::reconstructionWithR2P3D(
      *a_neighborhood->obj_ptr, *a_separator->obj_ptr,
      *a_r2p_weighting->obj_ptr);
}

void c_reconstructR2P3DChangeBehavior_RectCub(
    const c_R2PNeigh_RectCub* a_neighborhood, c_PlanarSep* a_separator,
    const c_OptimizationBehavior* a_optimization_behavior,
    const c_R2PWeighting* a_r2p_weighting) {
  assert(a_neighborhood != nullptr);
  assert(a_neighborhood->obj_ptr != nullptr);
  assert(a_separator != nullptr);
  assert(a_separator->obj_ptr != nullptr);
  assert(a_optimization_behavior != nullptr);
  assert(a_optimization_behavior->obj_ptr != nullptr);
  assert(a_r2p_weighting != nullptr);
  assert(a_r2p_weighting->obj_ptr != nullptr);
  (*a_separator->obj_ptr) = IRL::reconstructionWithR2P3D(
      *a_neighborhood->obj_ptr, *a_separator->obj_ptr,
      *a_optimization_behavior->obj_ptr, *a_r2p_weighting->obj_ptr);
}

void c_reconstructR2P2DDbg_RectCub(const c_R2PNeigh_RectCub* a_neighborhood,
                                   c_PlanarSep* a_separator) {
  assert(a_neighborhood != nullptr);
  assert(a_neighborhood->obj_ptr != nullptr);
  assert(a_separator != nullptr);
  assert(a_separator->obj_ptr != nullptr);
  (*a_separator->obj_ptr) = IRL::reconstructionWithR2P2DDebug(
      *a_neighborhood->obj_ptr, *a_separator->obj_ptr);
}

void c_reconstructR2P3DDbg_RectCub(const c_R2PNeigh_RectCub* a_neighborhood,
                                   c_PlanarSep* a_separator) {
  assert(a_neighborhood != nullptr);
  assert(a_neighborhood->obj_ptr != nullptr);
  assert(a_separator != nullptr);
  assert(a_separator->obj_ptr != nullptr);
  (*a_separator->obj_ptr) = IRL::reconstructionWithR2P3DDebug(
      *a_neighborhood->obj_ptr, *a_separator->obj_ptr);
}

void c_reconstructLVIRA2D_RectCub(const c_LVIRANeigh_RectCub* a_neighborhood,
                                  c_PlanarSep* a_separator) {
  assert(a_neighborhood != nullptr);
  assert(a_neighborhood->obj_ptr != nullptr);
  assert(a_separator != nullptr);
  assert(a_separator->obj_ptr != nullptr);
  (*a_separator->obj_ptr) = IRL::reconstructionWithLVIRA2D(
      *a_neighborhood->obj_ptr, *a_separator->obj_ptr);
}

void c_reconstructLVIRA3D_RectCub_Sep(
    const c_LVIRANeigh_RectCub* a_neighborhood, c_PlanarSep* a_separator) {
  assert(a_neighborhood != nullptr);
  assert(a_neighborhood->obj_ptr != nullptr);
  assert(a_separator != nullptr);
  assert(a_separator->obj_ptr != nullptr);
  (*a_separator->obj_ptr) = IRL::reconstructionWithLVIRA3D(
      *a_neighborhood->obj_ptr, *a_separator->obj_ptr);
}

void c_reconstructLVIRA3D_RectCub_Variant(
    const c_LVIRANeigh_RectCub* a_neighborhood,
    c_SeparatorVariant* a_separator) {
  assert(a_neighborhood != nullptr);
  assert(a_neighborhood->obj_ptr != nullptr);
  assert(a_separator != nullptr);
  assert(a_separator->obj_ptr != nullptr);
  if (IRL::PlanarSeparator* separator_guess =
          std::get_if<IRL::PlanarSeparator>(a_separator->obj_ptr)) {
    (*a_separator->obj_ptr) = IRL::reconstructionWithLVIRA3D(
        *a_neighborhood->obj_ptr, *separator_guess);
  } else {
    throw std::runtime_error(
        "When LVIRA3D is provided with a guess of the SeparatorVariant type, "
        "this active type needs to be PlanarSeparator");
  }
}

void c_reconstructLVIRA2D_Hex(const c_LVIRANeigh_Hex* a_neighborhood,
                              c_PlanarSep* a_separator) {
  assert(a_neighborhood != nullptr);
  assert(a_neighborhood->obj_ptr != nullptr);
  assert(a_separator != nullptr);
  assert(a_separator->obj_ptr != nullptr);
  (*a_separator->obj_ptr) = IRL::reconstructionWithLVIRA2D(
      *a_neighborhood->obj_ptr, *a_separator->obj_ptr);
}

void c_reconstructLVIRA3D_Hex(const c_LVIRANeigh_Hex* a_neighborhood,
                              c_PlanarSep* a_separator) {
  assert(a_neighborhood != nullptr);
  assert(a_neighborhood->obj_ptr != nullptr);
  assert(a_separator != nullptr);
  assert(a_separator->obj_ptr != nullptr);
  (*a_separator->obj_ptr) = IRL::reconstructionWithLVIRA3D(
      *a_neighborhood->obj_ptr, *a_separator->obj_ptr);
}

void c_reconstructLVIRA3D_Tet(const c_LVIRANeigh_Tet* a_neighborhood,
                              c_PlanarSep* a_separator) {
  assert(a_neighborhood != nullptr);
  assert(a_neighborhood->obj_ptr != nullptr);
  assert(a_separator != nullptr);
  assert(a_separator->obj_ptr != nullptr);
  (*a_separator->obj_ptr) = IRL::reconstructionWithLVIRA3D(
      *a_neighborhood->obj_ptr, *a_separator->obj_ptr);
}

}  // end extern C
