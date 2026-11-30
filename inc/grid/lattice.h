/**
 * @file grid/lattice.h
 * @brief The global lattice the grid module decomposes: cells, CPML, periodicity, cell size.
 *
 * The grid module's input. The application sets it once from the run configuration, after the
 * periodic plane-wave adjustment of the CPML, app::setup_domain, and before the decomposition; the
 * grid module reads it instead of the run configuration, docs/dev/Roadmap.md §2.5.
 */
#ifndef FDTD_GRID_LATTICE_H
#define FDTD_GRID_LATTICE_H

#include "core/constants.h"

#include <algorithm>
#include <cmath>

namespace fdtd::grid
{
/// the time step of a Courant number: dt = courant * d / c, d the smallest cell size
inline double time_step(double courant, double dx, double dy, double dz)
{
	return courant * std::min({dx, dy, dz}) / fdtd::constants::C0;
}

/// the largest Courant number of time_step that keeps the Yee scheme stable,
/// c dt sqrt(1/dx^2 + 1/dy^2 + 1/dz^2) <= 1: 1/sqrt(3) for cubic cells
inline double courant_limit(double dx, double dy, double dz)
{
	return 1.0 / (std::min({dx, dy, dz}) * std::sqrt(1.0 / (dx * dx) + 1.0 / (dy * dy) + 1.0 / (dz * dz)));
}

struct Lattice
{
	int cells[3] = {};      ///< global cells along x, y, z, CPML included
	int cpml[3] = {};       ///< CPML cells on each face along x, y, z
	int tfsf_inset[3] = {}; ///< TF/SF box inset from the inner domain along x, y, z in cells
	bool periodic_x = false; ///< periodic boundaries along x, z
	bool periodic_z = false; ///< periodic boundaries along x, z
	double d[3] = {};       ///< cell size along x, y, z in m
	double inv_d[3] = {};   ///< 1 / d in 1/m; set by set_lattice
	int inner(int a) const { return cells[a] - 2 * cpml[a]; } ///< global cells along a without the CPML
};

/// the lattice, valid once the application has set it
const Lattice &lattice();
/// set by the application before the decomposition, computes inv_d
void set_lattice(const Lattice &l);
} // namespace fdtd::grid

#endif
