/*
 * Copyright (C) 2021-2026 The ESPResSo project
 * Copyright (C) 2020 The waLBerla project
 *
 * This file is part of ESPResSo.
 *
 * ESPResSo is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * ESPResSo is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.
 */

/*
 * Lattice field accessors.
 * Adapted from the waLBerla source file
 * https://i10git.cs.fau.de/walberla/walberla/-/blob/a16141524c58ab88386e2a0f8fdd7c63c5edd704/python/lbmpy_walberla/templates/LatticeModel.tmpl.h
 */

#pragma once

#include <walberla/core/DataTypes.h>
#include <walberla/core/cell/Cell.h>
#include <walberla/core/cell/CellInterval.h>
#include <walberla/core/math/Matrix{{D}}.h>
#include <walberla/core/math/Vector{{D}}.h>

#include <walberla/field/GhostLayerField.h>
#include <walberla/stencil/{{stencil_name}}.h>

#include <array>
#include <cassert>
#include <iterator>
#include <tuple>
#include <vector>

namespace walberla {
namespace {{namespace}} {
namespace accessor {

namespace Population
{
    inline auto
    get( GhostLayerField< {{dtype}}, uint_t{ {{Q}}u } > const * pdf_field,
         Cell const & cell )
    {
        {{dtype}} const & xyz0 = pdf_field->get(cell, uint_t{ 0u });
        std::array<{{dtype}}, {{Q}}u> pop;
        {% for i in range(Q) -%}
            pop[{{i}}u] = pdf_field->getF( &xyz0, uint_t{ {{i}}u });
        {% endfor -%}
        return pop;
    }

    inline void
    set( GhostLayerField< {{dtype}}, uint_t{ {{Q}}u } > * pdf_field,
         std::array<{{dtype}}, {{Q}}u> const & pop,
         Cell const & cell )
    {
        {{dtype}} & xyz0 = pdf_field->get(cell, uint_t{ 0u });
        {% for i in range(Q) -%}
            pdf_field->getF( &xyz0, uint_t{ {{i}}u }) = pop[{{i}}u];
        {% endfor -%}
    }

    inline void
    set( GhostLayerField< {{dtype}}, uint_t{ {{Q}}u } > * pdf_field,
         GhostLayerField< {{dtype}}, uint_t{ {{D}}u } > * velocity_field,
         GhostLayerField< {{dtype}}, uint_t{ {{D}}u } > const * force_field,
         std::array<{{dtype}}, {{Q}}u> const & pop,
         Cell const & cell )
    {
        auto & xyz0 = pdf_field->get(cell, uint_t{ 0u });
        {% for i in range(Q) -%}
            const {{dtype}} f_{{i}} = pdf_field->getF( &xyz0, uint_t{ {{i}}u }) = pop[{{i}}u];
        {% endfor -%}

        {% for c in "xyz" -%}
            const auto {{c}} = cell.{{c}}();
        {% endfor -%}
        {{momentum_density_getter | substitute_force_getter_cpp | indent(8) }}
        const auto rho_inv = {{dtype}} {1} / rho;
        {% for i in range(D) -%}
            velocity_field->get(cell, uint_t{ {{i}}u }) = md_{{i}} * rho_inv;
        {% endfor -%}
    }

    inline void
    initialize( GhostLayerField< {{dtype}}, uint_t{ {{Q}}u } > * pdf_field,
                std::array<{{dtype}}, {{Q}}u> const & pop)
     {
         WALBERLA_FOR_ALL_CELLS_INCLUDING_GHOST_LAYER_XYZ(pdf_field, {
             {{dtype}} & xyz0 = pdf_field->get(x, y, z, uint_t{ 0u });
             {% for i in range(Q) -%}
                 pdf_field->getF( &xyz0, uint_t{ {{i}}u }) = pop[{{i}}u];
             {% endfor -%}
         });
     }

    inline auto
    get( GhostLayerField< {{dtype}}, uint_t{ {{Q}}u } > const * pdf_field,
         CellInterval const & ci )
    {
        std::vector< {{dtype}} > out;
        out.reserve(ci.numCells() * uint_t({{Q}}u));
        for (auto x = ci.xMin(); x <= ci.xMax(); ++x) {
            for (auto y = ci.yMin(); y <= ci.yMax(); ++y) {
                for (auto z = ci.zMin(); z <= ci.zMax(); ++z) {
                    {{dtype}} const & xyz0 = pdf_field->get(x, y, z, uint_t{ 0u });
                    {% for i in range(Q) -%}
                        out.emplace_back(pdf_field->getF( &xyz0, uint_t{ {{i}}u }));
                    {% endfor -%}
                }
            }
        }
        return out;
    }

    inline void
    set( GhostLayerField< {{dtype}}, uint_t{ {{Q}}u } > * pdf_field,
         std::vector< {{dtype}} > const & values,
         CellInterval const & ci )
    {
        assert(uint_c(values.size()) == ci.numCells() * uint_t({{Q}}u));
        auto pop = values.data();
        for (auto x = ci.xMin(); x <= ci.xMax(); ++x) {
            for (auto y = ci.yMin(); y <= ci.yMax(); ++y) {
                for (auto z = ci.zMin(); z <= ci.zMax(); ++z) {
                    {{dtype}} & xyz0 = pdf_field->get(x, y, z, uint_t{ 0u });
                    {% for i in range(Q) -%}
                        pdf_field->getF( &xyz0, uint_t{ {{i}}u }) = pop[{{i}}u];
                    {% endfor -%}
                    std::advance(pop, {{Q}});
                }
            }
        }
    }

    inline void
    set( GhostLayerField< {{dtype}}, uint_t{ {{Q}}u } > * pdf_field,
         GhostLayerField< {{dtype}}, uint_t{ {{D}}u } > * velocity_field,
         GhostLayerField< {{dtype}}, uint_t{ {{D}}u } > const * force_field,
         std::vector< {{dtype}} > const & values,
         CellInterval const & ci )
    {
        assert(uint_c(values.size()) == ci.numCells() * uint_t({{Q}}u));
        auto pop = values.data();
        for (auto x = ci.xMin(); x <= ci.xMax(); ++x) {
            for (auto y = ci.yMin(); y <= ci.yMax(); ++y) {
                for (auto z = ci.zMin(); z <= ci.zMax(); ++z) {
                    {{dtype}} & xyz0 = pdf_field->get(x, y, z, uint_t{ 0u });
                    {% for i in range(Q) -%}
                        const {{dtype}} f_{{i}} = pdf_field->getF( &xyz0, uint_t{ {{i}}u }) = pop[{{i}}u];
                    {% endfor -%}
                    {{momentum_density_getter | substitute_force_getter_cpp | indent(12) }}
                    const auto rho_inv = {{dtype}} {1} / rho;
                    {% for i in range(D) -%}
                        velocity_field->get(x, y, z, uint_t{ {{i}}u }) = md_{{i}} * rho_inv;
                    {% endfor -%}
                    std::advance(pop, {{Q}});
                }
            }
        }
    }
} // namespace Population

namespace Vector
{
    inline auto
    get( GhostLayerField< {{dtype}}, uint_t{ {{D}}u } > const * vec_field,
         Cell const & cell )
    {
        const {{dtype}} & xyz0 = vec_field->get(cell, uint_t{ 0u });
        Vector{{D}}< {{dtype}} > vec;
        {% for i in range(D) -%}
            vec[{{i}}] = vec_field->getF( &xyz0, uint_t{ {{i}}u });
        {% endfor -%}
        return vec;
    }

    inline void
    set( GhostLayerField< {{dtype}}, uint_t{ {{D}}u } > * vec_field,
         Vector{{D}}< {{dtype}} > const & vec,
         Cell const & cell )
    {
        {{dtype}} & xyz0 = vec_field->get(cell, uint_t{ 0u });
        {% for i in range(D) -%}
            vec_field->getF( &xyz0, uint_t{ {{i}}u }) = vec[{{i}}u];
        {% endfor -%}
    }

    inline void
    add( GhostLayerField< {{dtype}}, uint_t{ {{D}}u } > * vec_field,
         Vector{{D}}< {{dtype}} > const & vec,
         Cell const & cell )
    {
        {{dtype}} & xyz0 = vec_field->get(cell, uint_t{ 0u });
        {% for i in range(D) -%}
            vec_field->getF( &xyz0, uint_t{ {{i}}u }) += vec[{{i}}u];
        {% endfor -%}
    }

    inline void
    initialize( GhostLayerField< {{dtype}}, uint_t{ {{D}}u } > * vec_field,
                Vector{{D}}< {{dtype}} > const & vec)
     {
         WALBERLA_FOR_ALL_CELLS_INCLUDING_GHOST_LAYER_XYZ(vec_field, {
             {{dtype}} & xyz0 = vec_field->get(x, y, z, uint_t{ 0u });
             {% for i in range(D) -%}
                 vec_field->getF( &xyz0, uint_t{ {{i}}u }) = vec[{{i}}u];
             {% endfor -%}
         });
     }

    inline void
    add_to_all( GhostLayerField< {{dtype}}, uint_t{ {{D}}u } > * vec_field,
                Vector{{D}}< {{dtype}} > const & vec)
     {
         WALBERLA_FOR_ALL_CELLS_INCLUDING_GHOST_LAYER_XYZ(vec_field, {
             {{dtype}} & xyz0 = vec_field->get(x, y, z, uint_t{ 0u });
             {% for i in range(D) -%}
                 vec_field->getF( &xyz0, uint_t{ {{i}}u }) += vec[{{i}}u];
             {% endfor -%}
         });
     }

    inline auto
    get( GhostLayerField< {{dtype}}, uint_t{ {{D}}u } > const * vec_field,
         CellInterval const & ci )
    {
        std::vector< {{dtype}} > out;
        out.reserve(ci.numCells() * uint_t({{D}}u));
        for (auto x = ci.xMin(); x <= ci.xMax(); ++x) {
            for (auto y = ci.yMin(); y <= ci.yMax(); ++y) {
                for (auto z = ci.zMin(); z <= ci.zMax(); ++z) {
                    const {{dtype}} & xyz0 = vec_field->get(x, y, z, uint_t{ 0u });
                    {% for i in range(D) -%}
                      out.emplace_back(vec_field->getF( &xyz0, uint_t{ {{i}}u }));
                    {% endfor -%}
                }
            }
        }
        return out;
    }

    inline void
    set( GhostLayerField< {{dtype}}, uint_t{ {{D}}u } > * vec_field,
         std::vector< {{dtype}} > const & values,
         CellInterval const & ci )
    {
        assert(uint_c(values.size()) == ci.numCells() * uint_t({{D}}u));
        auto values_ptr = values.data();
        for (auto x = ci.xMin(); x <= ci.xMax(); ++x) {
            for (auto y = ci.yMin(); y <= ci.yMax(); ++y) {
                for (auto z = ci.zMin(); z <= ci.zMax(); ++z) {
                    {{dtype}} & xyz0 = vec_field->get(x, y, z, uint_t{ 0u });
                    {% for i in range(D) -%}
                        vec_field->getF( &xyz0, uint_t{ {{i}}u }) = values_ptr[{{i}}u];
                    {% endfor -%}
                    std::advance(values_ptr, {{D}});
                }
            }
        }
    }
} // namespace Vector

namespace EquilibriumDistribution
{
    inline {{dtype}}
    get( stencil::Direction const direction,
         Vector{{D}}< {{dtype}} > const & u = Vector{{D}}< {{dtype}} >( {{dtype}} {0} ),
         {{dtype}} rho = {{dtype}} {1} )
    {
        {% if not compressible %}
        rho -= {{dtype}} {1};
        {% endif %}
        {{equilibrium_from_direction}}
    }
} // namespace EquilibriumDistribution

namespace Equilibrium
{
    inline void
    set( GhostLayerField< {{dtype}}, uint_t{ {{Q}}u } > * pdf_field,
         Vector{{D}}< {{dtype}} > const & u,
         {{dtype}} const rho,
         Cell const & cell )
    {
        {%if not compressible %}
        rho -= {{dtype}} {1};
        {%endif %}

        {%if zero_centered %}
        {{dtype}} delta_rho = rho - {{dtype}} {1};
        {%endif %}

        {{dtype}} & xyz0 = pdf_field->get(cell, uint_t{ 0u });
        {% for eqTerm in equilibrium -%}
            pdf_field->getF( &xyz0, uint_t{ {{ loop.index0 }}u }) = {{eqTerm}};
        {% endfor -%}
    }
} // namespace Equilibrium

namespace Density
{
    inline {{dtype}}
    get( GhostLayerField< {{dtype}}, uint_t{ {{Q}}u } > const * pdf_field,
         {{dtype}} const density,
         Cell const & cell )
    {
        const {{dtype}} & xyz0 = pdf_field->get(cell, uint_t{ 0u });
        {% for i in range(Q) -%}
            const {{dtype}} f_{{i}} = pdf_field->getF( &xyz0, uint_t{ {{i}}u });
        {% endfor -%}
        {{density_getters_adjust | indent(8)}}
        return rho;
    }

    inline void
    set( GhostLayerField< {{dtype}}, uint_t{ {{Q}}u } > * pdf_field,
         {{dtype}} const rho_in,
         {{dtype}} const density,
         Cell const & cell )
    {
        const {{dtype}} & xyz0 = pdf_field->get(cell, uint_t{ 0u });
        {% for i in range(Q) -%}
            const {{dtype}} f_{{i}} = pdf_field->getF( &xyz0, uint_t{ {{i}}u });
        {% endfor -%}

        {{unshifted_momentum_density_getter | indent(8)}}

        // calculate current velocity (before density change)
        const {{dtype}} conversion = {{dtype}} {1} / rho;
        Vector{{D}}< {{dtype}} > velocity;
        {% for i in range(D) -%}
            velocity[{{i}}u] = momdensity_{{i}} * conversion;
        {% endfor %}

        Equilibrium::set(pdf_field, velocity, rho_in / density {%if not compressible %} + {{dtype}} {1} {%endif%}, cell);
    }

    inline std::vector< {{dtype}} >
    get( GhostLayerField< {{dtype}}, uint_t{ {{Q}}u } > const * pdf_field,
        {{dtype}} const density,
         CellInterval const & ci )
    {
        std::vector< {{dtype}} > out;
        out.reserve(ci.numCells());
        for (auto x = ci.xMin(); x <= ci.xMax(); ++x) {
            for (auto y = ci.yMin(); y <= ci.yMax(); ++y) {
                for (auto z = ci.zMin(); z <= ci.zMax(); ++z) {
                    const {{dtype}} & xyz0 = pdf_field->get(x, y, z, uint_t{ 0u });
                    {% for i in range(Q) -%}
                        const {{dtype}} f_{{i}} = pdf_field->getF( &xyz0, uint_t{ {{i}}u });
                    {% endfor -%}
                    {{density_getters_adjust | indent(12)}}
                    out.emplace_back(rho);
                }
            }
        }
        return out;
    }

    inline void
    set( GhostLayerField< {{dtype}}, uint_t{ {{Q}}u } > * pdf_field,
         std::vector< {{dtype}} > const & values,
         {{dtype}} const density,
         CellInterval const & ci )
    {
        assert(uint_c(values.size()) == ci.numCells());
        auto values_it = values.begin();
        auto const density_inv = {{dtype}} {1} / density;
        for (auto x = ci.xMin(); x <= ci.xMax(); ++x) {
            for (auto y = ci.yMin(); y <= ci.yMax(); ++y) {
                for (auto z = ci.zMin(); z <= ci.zMax(); ++z) {
                    const {{dtype}} & xyz0 = pdf_field->get(x, y, z, uint_t{ 0u });
                    {% for i in range(Q) -%}
                        const {{dtype}} f_{{i}} = pdf_field->getF( &xyz0, uint_t{ {{i}}u });
                    {% endfor -%}

                    {{unshifted_momentum_density_getter | indent(12)}}

                    // calculate current velocity (before density change)
                    const {{dtype}} conversion = {{dtype}} {1} / rho;
                    Vector{{D}}< {{dtype}} > velocity;
                    {% for i in range(D) -%}
                        velocity[{{i}}u] = momdensity_{{i}} * conversion;
                    {% endfor %}

                    Equilibrium::set(pdf_field, velocity, *values_it * density_inv {%if not compressible %} + {{dtype}} {1} {%endif%}, Cell{x, y, z});
                    ++values_it;
                }
            }
        }
    }
} // namespace Density

namespace Velocity
{
    inline auto
    get( GhostLayerField< {{dtype}}, uint_t{ {{Q}}u } > const * pdf_field,
         GhostLayerField< {{dtype}}, uint_t{ {{D}}u } > const * force_field,
         Cell const & cell )
    {
        const {{dtype}} & xyz0 = pdf_field->get(cell, uint_t{ 0u });
        {% for i in range(Q) -%}
            const {{dtype}} f_{{i}} = pdf_field->getF( &xyz0, uint_t{ {{i}}u });
        {% endfor -%}

        {% for c in "xyz" -%}
            const auto {{c}} = cell.{{c}}();
        {% endfor -%}
        {{momentum_density_getter | substitute_force_getter_cpp | indent(8) }}
        const {{dtype}} rho_inv = {{dtype}} {1} / rho;

        return Vector3<{{dtype}}>(md_0 * rho_inv, md_1 * rho_inv, md_2 * rho_inv);
    }

    inline auto
    get( GhostLayerField< {{dtype}}, uint_t{ {{Q}}u } > const * pdf_field,
         GhostLayerField< {{dtype}}, uint_t{ {{D}}u } > const * force_field,
         CellInterval const & ci )
    {
        std::vector< {{dtype}} > out;
        out.reserve(ci.numCells() * uint_t({{D}}u));
        for (auto x = ci.xMin(); x <= ci.xMax(); ++x) {
            for (auto y = ci.yMin(); y <= ci.yMax(); ++y) {
                for (auto z = ci.zMin(); z <= ci.zMax(); ++z) {
                    const {{dtype}} & xyz0 = pdf_field->get(x, y, z, uint_t{ 0u });
                    {% for i in range(Q) -%}
                        const {{dtype}} f_{{i}} = pdf_field->getF( &xyz0, uint_t{ {{i}}u });
                    {% endfor -%}
                    {{momentum_density_getter | substitute_force_getter_cpp | indent(12) }}
                    const {{dtype}} rho_inv = {{dtype}} {1} / rho;
                    {% for i in range(D) -%}
                        out.emplace_back(md_{{i}} * rho_inv);
                    {% endfor -%}
                }
            }
        }
        return out;
    }

    inline void
    set( GhostLayerField< {{dtype}}, uint_t{ {{Q}}u } > * pdf_field,
         GhostLayerField< {{dtype}}, uint_t{ {{D}}u } > * velocity_field,
         GhostLayerField< {{dtype}}, uint_t{ {{D}}u } > const * force_field,
         Vector{{D}}< {{dtype}} > const & u,
         Cell const & cell )
    {
        const {{dtype}} & xyz0 = pdf_field->get(cell, uint_t{ 0u });
        {% for i in range(Q) -%}
            const {{dtype}} f_{{i}} = pdf_field->getF( &xyz0, uint_t{ {{i}}u });
        {% endfor -%}
        {{density_getters | indent(8)}}

        {% for c in "xyz" -%}
            const auto {{c}} = cell.{{c}}();
        {% endfor -%}
        {{density_velocity_setter_macroscopic_values | substitute_force_getter_cpp | indent(8)}}
        {% for i in range(D) -%}
            velocity_field->get(x, y, z, uint_t{ {{i}}u }) = u[{{i}}u];
        {% endfor %}

        Equilibrium::set(pdf_field, Vector{{D}}<{{dtype}}>({% for i in range(D) %}u_{{i}}{% if not loop.last %}, {% endif %}{% endfor %}), rho {%if not compressible %} + {{dtype}} {1} {%endif%}, cell);
    }

    inline void
    set( GhostLayerField< {{dtype}}, uint_t{ {{Q}}u } > * pdf_field,
         GhostLayerField< {{dtype}}, uint_t{ {{D}}u } > * velocity_field,
         GhostLayerField< {{dtype}}, uint_t{ {{D}}u } > const * force_field,
         std::vector< {{dtype}} > const & values,
         CellInterval const & ci )
    {
        assert(uint_c(values.size()) == ci.numCells() * uint_t({{D}}u));
        auto u = values.data();
        for (auto x = ci.xMin(); x <= ci.xMax(); ++x) {
            for (auto y = ci.yMin(); y <= ci.yMax(); ++y) {
                for (auto z = ci.zMin(); z <= ci.zMax(); ++z) {
                    {{dtype}} & pdf_xyz0 = pdf_field->get(x, y, z, uint_t{ 0u });
                    {{dtype}} & vel_xyz0 = velocity_field->get(x, y, z, uint_t{ 0u });
                    {% for i in range(Q) -%}
                        const {{dtype}} f_{{i}} = pdf_field->getF( &pdf_xyz0, uint_t{ {{i}}u });
                    {% endfor -%}
                    {{density_getters | indent(8)}}

                    {{density_velocity_setter_macroscopic_values | substitute_force_getter_cpp | indent(8)}}
                    {% for i in range(D) -%}
                        velocity_field->getF( &vel_xyz0, uint_t{ {{i}}u }) = u[{{i}}u];
                    {% endfor %}
                    std::advance(u, {{D}});

                    Equilibrium::set(pdf_field, Vector{{D}}<{{dtype}}>({% for i in range(D) %}u_{{i}}{% if not loop.last %}, {% endif %}{% endfor %}), rho {%if not compressible %} + {{dtype}} {1} {%endif%}, Cell{x, y, z});
                }
            }
        }
    }
} // namespace Velocity

namespace Force
{
    inline void
    set( GhostLayerField< {{dtype}}, uint_t{ {{Q}}u } > const * pdf_field,
         GhostLayerField< {{dtype}}, uint_t{ {{D}}u } > * velocity_field,
         GhostLayerField< {{dtype}}, uint_t{ {{D}}u } > * force_field,
         Vector{{D}}< {{dtype}} > const & force,
         {{dtype}} const density,
         Cell const & cell )
    {
        {{dtype}} const & pdf_xyz0 = pdf_field->get(cell, uint_t{ 0u });
        {{dtype}} & vel_xyz0 = velocity_field->get(cell, uint_t{ 0u });
        {{dtype}} & laf_xyz0 = force_field->get(cell, uint_t{ 0u });
        {% for i in range(Q) -%}
            const {{dtype}} f_{{i}} = pdf_field->getF( &pdf_xyz0, uint_t{ {{i}}u });
        {% endfor -%}

        {{momentum_density_getter_force_setter | substitute_force_getter_pattern("force->get\(x, ?y, ?z, ?([0-9])u?\)", "force[\g<1>u]") | indent(8) }}
        auto const rho_inv = {{dtype}} {1} / rho;

        {% for i in range(D) -%}
            force_field->getF( &laf_xyz0, uint_t{ {{i}}u }) = force[{{i}}u] / density;
        {% endfor %}

        {% for i in range(D) -%}
            velocity_field->getF( &vel_xyz0, uint_t{ {{i}}u }) = md_{{i}} * rho_inv;
        {% endfor %}
    }

    inline void
    set( GhostLayerField< {{dtype}}, uint_t{ {{Q}}u } > const * pdf_field,
         GhostLayerField< {{dtype}}, uint_t{ {{D}}u } > * velocity_field,
         GhostLayerField< {{dtype}}, uint_t{ {{D}}u } > * force_field,
         std::vector< {{dtype}} > const & values,
         {{dtype}} const density,
         CellInterval const & ci )
    {
        assert(uint_c(values.size()) == ci.numCells() * uint_t({{D}}u));
        auto force = values.data();
        auto const density_inv = {{dtype}} {1} / density;
        for (auto x = ci.xMin(); x <= ci.xMax(); ++x) {
            for (auto y = ci.yMin(); y <= ci.yMax(); ++y) {
                for (auto z = ci.zMin(); z <= ci.zMax(); ++z) {
                    {{dtype}} const & pdf_xyz0 = pdf_field->get(x, y, z, uint_t{ 0u });
                    {{dtype}} & vel_xyz0 = velocity_field->get(x, y, z, uint_t{ 0u });
                    {{dtype}} & laf_xyz0 = force_field->get(x, y, z, uint_t{ 0u });
                    {% for i in range(Q) -%}
                        const {{dtype}} f_{{i}} = pdf_field->getF( &pdf_xyz0, uint_t{ {{i}}u });
                    {% endfor -%}

                    {{momentum_density_getter_force_setter | substitute_force_getter_pattern("force->get\(x, ?y, ?z, ?([0-9])u?\)", "force[\g<1>u]") | indent(12) }}
                    auto const rho_inv = {{dtype}} {1} / rho;

                    {% for i in range(D) -%}
                        force_field->getF( &laf_xyz0, uint_t{ {{i}}u }) = force[{{i}}u] * density_inv;
                    {% endfor %}

                    {% for i in range(D) -%}
                        velocity_field->getF( &vel_xyz0, uint_t{ {{i}}u }) = md_{{i}} * rho_inv;
                    {% endfor %}

                    std::advance(force, {{D}});
                }
            }
        }
    }
} // namespace Force

namespace MomentumDensity
{
    inline auto
    reduce( GhostLayerField< {{dtype}}, uint_t{ {{Q}}u } > const * pdf_field,
            GhostLayerField< {{dtype}}, uint_t{ {{D}}u } > const * force_field,
            {{dtype}} const density)
    {
        Vector{{D}}< {{dtype}} > momentumDensity({{dtype}} {0});
        for(auto z = 0; z < pdf_field->zSize(); ++z) {
            for(auto y = 0; y < pdf_field->ySize(); ++y) {
                for(auto x = 0; x < pdf_field->xSize(); ++x) {
                    const {{dtype}} & xyz0 = pdf_field->get(x, y, z, uint_t{ 0u });
                    {% for i in range(1 if zero_centered else 0, Q) -%}
                        const {{dtype}} f_{{i}} = pdf_field->getF( &xyz0, uint_t{ {{i}}u });
                    {% endfor -%}

                    {{momentum_density_getter | substitute_force_getter_cpp |
                      remove_intermediate_variable("rho") |
                      remove_intermediate_variable("delta_rho") | indent(8) }}

                    {% for i in range(D) -%}
                        momentumDensity[{{i}}u] += md_{{i}} * density;
                    {% endfor %}
                }
            }
        }
        return momentumDensity;
    }
} // namespace MomentumDensity

namespace PressureTensor
{
    inline auto
    get( GhostLayerField< {{dtype}}, uint_t{ {{Q}}u } > const * pdf_field,
         {{dtype}} const density, Cell const & cell )
   {
        const int x = cell[0];
        const int y = cell[1];
        const int z = cell[2];
        {% for i in range(1, Q) -%}
            const {{dtype}} f_{{i}} = pdf_field->get({{inv_neighbor_dir[i][0]}} + x,
                                                     {{inv_neighbor_dir[i][1]}} + y,
                                                     {{inv_neighbor_dir[i][2]}} + z,
                                                     uint_t{ {{i}}u });
        {% endfor -%}

        {{second_momentum_getter | indent(8) }}

        Matrix{{D}}< {{dtype}} > pressureTensor;
        {% for i in range(D) -%}
            {% for j in range(D) -%}
                pressureTensor[{{i*D+j}}u] = p_{{i*D+j}};
            {% endfor %}
        {% endfor %}
        return pressureTensor * density;
   }

    inline auto
    get( GhostLayerField< {{dtype}}, uint_t{ {{Q}}u } > const * pdf_field,
         {{dtype}} const density, CellInterval const & ci )
    {
        std::vector< {{dtype}} > out;
        out.reserve(ci.numCells() * uint_t({{D**2}}u));
        for (auto x = ci.xMin(); x <= ci.xMax(); ++x) {
            for (auto y = ci.yMin(); y <= ci.yMax(); ++y) {
                for (auto z = ci.zMin(); z <= ci.zMax(); ++z) {
                    {% for i in range(1, Q) -%}
                        const {{dtype}} f_{{i}} = pdf_field->get({{inv_neighbor_dir[i][0]}} + x,
                                                                 {{inv_neighbor_dir[i][1]}} + y,
                                                                 {{inv_neighbor_dir[i][2]}} + z,
                                                                 uint_t{ {{i}}u });
                    {% endfor -%}

                    {{second_momentum_getter | indent(12) }}

                    {% for i in range(D) -%}
                        {% for j in range(D) -%}
                            out.emplace_back(p_{{i*D+j}} * density);
                        {% endfor %}
                    {% endfor %}
                }
            }
        }
        return out;
    }

    inline auto
    reduce( GhostLayerField< {{dtype}}, uint_t{ {{Q}}u } > const * pdf_field,
            {{dtype}} const density )
    {
        Matrix{{D}}< {{dtype}} > pressureTensor({{dtype}} {0});
        for(auto z = 0; z < pdf_field->zSize(); ++z) {
            for(auto y = 0; y < pdf_field->ySize(); ++y) {
                for(auto x = 0; x < pdf_field->xSize(); ++x) {
                    {% for i in range(1, Q) -%}
                        const {{dtype}} f_{{i}} = pdf_field->get({{inv_neighbor_dir[i][0]}} + x,
                                                                 {{inv_neighbor_dir[i][1]}} + y,
                                                                 {{inv_neighbor_dir[i][2]}} + z,
                                                                 uint_t{ {{i}}u });
                    {% endfor -%}

                    {{second_momentum_getter | indent(8) }}

                    {% for i in range(D) -%}
                        {% for j in range(D) -%}
                            pressureTensor[{{i*D+j}}u] += p_{{i*D+j}};
                        {% endfor %}
                    {% endfor %}
                }
            }
        }
        return pressureTensor * density;
    }
} // namespace PressureTensor

} // namespace accessor
} // namespace {{namespace}}
} // namespace walberla
