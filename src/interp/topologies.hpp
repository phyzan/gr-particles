#pragma once

#include "amr/topology.hpp"


// The topologies that the compiled module supports. To add one, add it here and to TopologyGetter below
enum class TopologyType : uint8_t {
    Cartesian3D,
    CylindricalShell,
    SphericalShell,
};

namespace detail{

template<TopologyType Type>
struct TopologyGetter; // if the compiler points here, this TopologyType has no line below

template<> struct TopologyGetter<TopologyType::Cartesian3D>      { using type = topo::FreeBox<3>; };
template<> struct TopologyGetter<TopologyType::CylindricalShell> { using type = topo::CylindricalShell; };
template<> struct TopologyGetter<TopologyType::SphericalShell>   { using type = topo::SphericalShell; };

} // namespace detail

// The topology class of a TopologyType, e.g. oct::BlockForest<Real, GetTopology<TopologyType::SphericalShell>>
template<TopologyType Type>
using GetTopology = typename detail::TopologyGetter<Type>::type;