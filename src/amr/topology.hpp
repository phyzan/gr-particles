#pragma once

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <stdexcept>
#include <tuple>
#include <type_traits>
#include <utility>

#include <ndspan/ndspan.hpp>


/*
The topology of a rectangular domain: what happens when a point leaves it through one of its faces.

In all the comments below:
    x is the direction being crossed. The point leaves through the face at xmin or xmax.
    y is any other direction. Crossing x may also change y.

The class name tells how x behaves. The template parameter `Type` tells how y behaves.
*/
namespace topo{


enum class Side : uint8_t {
	Lower, // e.g. xmin
	Upper, // e.g. xmax
};


enum class DirectionType : uint8_t {
	Split,  // The two faces are not glued to each other. Each one is either free, or glued to itself.
	Bridge, // The two faces are glued to each other. Leaving through one enters through the other.
};


/*
What happens to y when x is crossed:

    y' = y + shift * (ymax - ymin)                  without a flip
    y' = ymin + ymax - y + shift * (ymax - ymin)    with a flip

    shift = m / (1 + m + n)

The shift is a fraction of the domain, always in [0, 1). m = 0 means no shift.
A shift is only possible if y is a Bridge, because a shifted point may pass ymax and must re-enter at ymin.

The default is the identity, y' = y.

This is only the common part of the classes below, which decide what values are allowed.
*/
class FaceOperator{
public:

	// y' = y
	constexpr FaceOperator() = default;

	constexpr bool flip() const {
		return flip_;
	}

	/*
	-1 if y is flipped, 1 otherwise. The y-component of a vector is multiplied by this.

	This is only about y, not about x, the direction being crossed. The x-component also changes sign if x is a Split,
	because the point comes back in through the face it left from. That follows from the type of x, so it is not stored
	here. E.g. at a pole, theta is reversed, although sign() is 1 for both r and phi.
	*/
	constexpr int8_t sign() const {
		return flip_ ? -1 : 1;
	}

	// Numerator of the shift
	constexpr uint32_t num() const {
		return m_;
	}

	// Denominator of the shift. Never zero
	constexpr uint32_t den() const {
		return 1 + m_ + n_;
	}

	constexpr bool is_identity() const {
		return !flip_ && m_ == 0;
	}

	// y' from y, as above
	template<typename T>
	constexpr T apply(T y, T ymin, T ymax) const {
		if (flip_){
			const bool inside = y >= ymin && y <= ymax;
			y = ymin + ymax - y;
			if (inside){
				y = std::clamp(y, ymin, ymax); // roundoff must not push it past a face
			}
		}
		if (m_ != 0){
			y += (ymax - ymin) * m_ / this->den();
		}
		return y;
	}

	// True if the shift is a whole number of blocks, when there are `nblocks` root blocks along y
	constexpr bool fits(uint64_t nblocks) const {
		return nblocks * num() % den() == 0;
	}

protected:

	constexpr FaceOperator(bool flip, uint32_t m, uint32_t n) : flip_(flip), m_(m), n_(n) {}

private:
	bool flip_ = false;
	uint32_t m_ = 0;
	uint32_t n_ = 0;
};


/*
x is a Split. This is what happens to y at ONE of the faces of x.

If the face is glued to itself, the point comes back in through the same face, and y changes as described here.
Crossing the same face twice must return to the starting point. So, without a flip, the shift can only be 0 or 1/2.
With a flip any shift is allowed, because the second crossing cancels the first.

If the maps of ALL the other directions are the identity at this face, then the face is free: nothing is glued there,
and it needs a boundary condition.
*/
template<DirectionType Type>
class AcrossSplitFace : public FaceOperator{
public:

	// y' = y
	constexpr AcrossSplitFace() = default;

	// y is a Split: it can be flipped, but never shifted
	constexpr AcrossSplitFace(bool flip) requires (Type == DirectionType::Split)
		: FaceOperator(flip, 0, 0) {}

	// y is a Bridge: it can be flipped, and shifted by half the domain.
	// E.g. {false, true} at a pole, where y is the azimuth
	constexpr AcrossSplitFace(bool flip, bool half_shift) requires (Type == DirectionType::Bridge)
		: FaceOperator(flip, half_shift ? 1 : 0, 0) {}

	// y is a Bridge: it is flipped, and then shifted by any fraction m / (1 + m + n)
	static constexpr AcrossSplitFace flipped(uint32_t m, uint32_t n) requires (Type == DirectionType::Bridge) {
		return AcrossSplitFace(true, m, n);
	}

private:
	constexpr AcrossSplitFace(bool flip, uint32_t m, uint32_t n) : FaceOperator(flip, m, n) {}
};


/*
x is a Split. This is what happens to y at BOTH faces of x.
The two faces are independent: one can be free and the other glued to itself.
*/
template<DirectionType Type>
class AcrossSplit{
public:

	// y' = y at both faces
	constexpr AcrossSplit() = default;

	constexpr AcrossSplit(AcrossSplitFace<Type> at_xmin, AcrossSplitFace<Type> at_xmax)
		: lower_(at_xmin), upper_(at_xmax) {}

	// The map that applies when leaving through this side of x
	constexpr const AcrossSplitFace<Type>& at(Side side) const {
		return side == Side::Lower ? lower_ : upper_;
	}

private:
	AcrossSplitFace<Type> lower_{};
	AcrossSplitFace<Type> upper_{};
};


/*
What happens to the azimuth at a pole, or at an axis: the point comes back in on the other side of it, half a turn away.
The azimuth must be a Bridge, and cover the full circle.
*/
inline constexpr AcrossSplitFace<DirectionType::Bridge> half_turn{false, true};


/*
x is a Bridge: xmin and xmax are glued to each other. This is what happens to y when x is crossed.

The map given to the constructor is the one that applies when leaving through XMAX.
Leaving through xmin applies the inverse, which is derived, so the two can never disagree.

If the maps of all the other directions are the identity, x is simply periodic.
*/
template<DirectionType Type>
class AcrossBridge : public FaceOperator{
public:

	// y' = y
	constexpr AcrossBridge() = default;

	// y is a Split: it can be flipped, but never shifted
	constexpr AcrossBridge(bool flip) requires (Type == DirectionType::Split)
		: FaceOperator(flip, 0, 0) {}

	// y is a Bridge: it can be flipped, and shifted by any fraction m / (1 + m + n)
	constexpr AcrossBridge(bool flip, uint32_t m, uint32_t n) requires (Type == DirectionType::Bridge)
		: FaceOperator(flip, m, n) {}

	// The map that undoes this one
	constexpr AcrossBridge inverse() const {
		if constexpr (Type == DirectionType::Bridge){
			if (!this->flip() && this->num() != 0){
				// 1 - m/(1 + m + n) = (n + 1)/(1 + m + n)
				return AcrossBridge(false, this->den() - this->num(), this->num() - 1);
			}
		}
		return *this; // the identity, and every map with a flip, undo themselves
	}

	// The map that applies when leaving through this side of x
	constexpr AcrossBridge at(Side side) const {
		return side == Side::Upper ? *this : this->inverse();
	}
};


// What happens to a direction of type `Affected` when one of type `Crossed` is crossed
template<DirectionType Crossed, DirectionType Affected>
using Across = std::conditional_t<Crossed == DirectionType::Bridge, AcrossBridge<Affected>, AcrossSplit<Affected>>;


namespace detail{

// The k-th of the directions other than i: k if it comes before i, and k + 1 if it comes after
constexpr size_t other_direction(size_t i, size_t k){
	return k < i ? k : k + 1;
}

template<size_t I, typename Others, DirectionType... Types>
struct CrossingOf;

template<size_t I, size_t... K, DirectionType... Types>
struct CrossingOf<I, std::index_sequence<K...>, Types...>{
	static constexpr std::array<DirectionType, sizeof...(Types)> types{Types...};
	using type = std::tuple<Across<types[I], types[other_direction(I, K)]>...>;
};

} // namespace topo::detail


/*
The type of each direction, in order. An empty object, that passes them to the constructor of Topology.

Crossing<I> describes what happens when direction I is crossed: it is a tuple of Dim - 1 maps, one for each OTHER
direction, in increasing order.
*/
template<DirectionType... Types>
struct topo_type{
	template<size_t I>
	using Crossing = typename detail::CrossingOf<I, std::make_index_sequence<sizeof...(Types) - 1>, Types...>::type;
};


/*
The whole topology.

To define one, derive a class whose constructor takes no arguments and is constexpr, like SphericalShell below.
It passes the type of each direction as a topo_type, and then one Crossing per direction.
Not every combination of maps is consistent. If it is not, the constructor throws, so a constexpr object does not compile.

To use one:

	// static constexpr, so that the compiler knows all the maps, and resolve() reads nothing from it at run time
	static constexpr SphericalShell topology{};

	// Once the number of root blocks is known: the shifts must be a whole number of them
	if (!topology.fits(nblocks)) { throw ...; }

	// To read a field at a point x that may be outside of the domain, read it at x_in instead.
	// The component d of a vector (or covector) must then be multiplied by sign[d].
	std::array<double, 3> x_in;
	const std::array<int8_t, 3> sign = topology.resolve(x_in, x, xmin, xmax);

	// To find a neighbour of the block (i, j, k), here the one before it along theta, with n[d] blocks along d
	std::array<int64_t, 3> idx{i, j - 1, k};
	const std::array<int8_t, 3> sign = topology.resolve_index(idx, idx, n);

	// Only a free face needs a boundary condition
	static_assert(topology.is_free(0, Side::Lower));

The topology does not know the range of the coordinates, e.g. that theta goes from 0 to pi. Whoever sets the range
must check that it matches.
*/
template<size_t N>
class Topology{
public:
	static constexpr size_t Dim = N;
	static_assert(Dim > 0, "A topology needs at least one direction");

	/*
	Takes the type of each direction, and then Crossing<0>, Crossing<1>, ... of that topo_type. The crossings can be left
	out, if crossing a direction never changes another one. Then every Split is free, and every Bridge is simply periodic.
	*/
	template<DirectionType... Types, typename... C>
	requires (sizeof...(Types) == Dim && (sizeof...(C) == Dim || sizeof...(C) == 0))
	constexpr explicit Topology(topo_type<Types...> /**/, const C&... crossings) : types{Types...} {
		[&]<size_t... I>(std::index_sequence<I...>){
			(this->fill_table<I, typename topo_type<Types...>::template Crossing<I>>(crossings), ...);
		}(std::index_sequence_for<C...>{});

		// If the compiler points here, the topology being defined is not consistent
		if (!this->shifts_are_undone() || !this->corners_agree()){
			throw std::invalid_argument("Inconsistent topology: see Topology::shifts_are_undone and Topology::corners_agree");
		}

		ndspan::for_each<ndspan::Fastest::Right>([&](size_t x, size_t side, size_t y){
			period_ = std::lcm(period_, 2 * int64_t{table_[x][side][y].den()});
		}, Dim, size_t{2}, Dim);
	}

	// True if nothing is glued to this face of direction d, so it needs a boundary condition
	constexpr bool is_free(size_t d, Side side) const {
		return types[d] == DirectionType::Split && all_identity(table_[d][static_cast<size_t>(side)]);
	}

	// True if every shift is a whole number of root blocks. nblocks[d] is the number of root blocks along d.
	// A direction that is never shifted accepts any number.
	template<typename Int = uint32_t> // the default is for calling it simply as fits({4, 4, 8})
	constexpr bool fits(const std::array<Int, Dim>& nblocks) const {
		bool fit = true;
		ndspan::for_each<ndspan::Fastest::Right>([&](size_t x, size_t side, size_t y){
			fit = fit && table_[x][side][y].fits(nblocks[y]);
		}, Dim, size_t{2}, Dim);
		return fit;
	}

	/*
	Brings the point x back into the domain [xmin, xmax], through any number of glued faces, and writes it to x_out, which
	can be x itself. Returns the sign of each direction: -1 if it is reversed there, 1 otherwise. The components of a vector
	are multiplied by it.

	A point on a face stays there, except that the xmax of a simply periodic direction becomes exactly xmin.
	A point past a free face stays outside in that direction. A NaN stays a NaN.
	xmax must be greater than xmin in every direction, which BlockForest checks.
	*/
	template<typename T>
	[[gnu::always_inline]] constexpr std::array<int8_t, Dim> resolve(std::array<T, Dim>& x_out, const std::array<T, Dim>& x, const std::array<T, Dim>& xmin, const std::array<T, Dim>& xmax) const {
		static_assert(!std::is_integral_v<T>, "`T` must not be an integral type");
		std::array<int8_t, Dim> sign{};
		sign.fill(1);
		x_out = x;

		// Unrolled, so that X is a constant in each step and the compiler knows which maps apply. Several times faster
		#pragma GCC unroll 8
		for (size_t X = 0; X < Dim; ++X){
			this->skip_periods(x_out[X], xmin[X], xmax[X], X);
		}
		
		bool crossed = true;
		while (crossed){
			crossed = false;
			#pragma GCC unroll 8
			for (size_t X = 0; X < Dim; ++X){
				crossed |=
					this->cross<Side::Lower>(X, x_out, sign, xmin, xmax) ||
					this->cross<Side::Upper>(X, x_out, sign, xmin, xmax);
			}
		}
		return sign;
	}

	/*
	The same for the index of a block, which goes from 0 to n[d] - 1, with n[d] the number of blocks along d at its level.
	It resolves the centre of the block, which is exact. Past a free face the index stays outside, e.g. -1.
	The topology must fit the number of root blocks, see fits().
	*/
	template<typename Int>
	constexpr std::array<int8_t, Dim> resolve_index(std::array<Int, Dim>& idx_out, const std::array<Int, Dim>& idx, const std::array<Int, Dim>& n) const {
		static_assert(std::is_integral_v<Int> && std::is_signed_v<Int>, "`Int` must be a signed integer, as an index can be negative");
		assert(this->fits(n) && "A shift is not a whole number of blocks");
		std::array<double, Dim> x{}, xmin{}, xmax{};
		for (size_t d = 0; d < Dim; ++d){
			x[d] = idx[d] + 0.5;
			xmax[d] = n[d];
		}
		const std::array<int8_t, Dim> sign = this->resolve(x, x, xmin, xmax);
		for (size_t d = 0; d < Dim; ++d){
			idx_out[d] = static_cast<Int>(std::floor(x[d])); // not a plain cast: -0.5, past a free face, must give -1
		}
		return sign;
	}

private:

	// All the maps, as table_[crossed][side][affected], where side is 0 for Lower and 1 for Upper.
	// The entries with crossed == affected are not used, and stay the identity.
	using Table = std::array<std::array<std::array<FaceOperator, Dim>, 2>, Dim>;

	template<size_t I, typename Crossing>
	constexpr void fill_table(const Crossing& crossing) {
		[&]<size_t... K>(std::index_sequence<K...>){
			((table_[I][0][detail::other_direction(I, K)] = std::get<K>(crossing).at(Side::Lower)), ...);
			((table_[I][1][detail::other_direction(I, K)] = std::get<K>(crossing).at(Side::Upper)), ...);
		}(std::make_index_sequence<Dim - 1>{});
	}

	static constexpr bool all_identity(const std::array<FaceOperator, Dim>& maps){
		for (const FaceOperator& map : maps){
			if (!map.is_identity()){
				return false;
			}
		}
		return true;
	}

	/*
	True if applying a1 and then a2 is the same as applying b1 and then b2, up to whole turns.

	In units of the domain, and up to whole turns, a map is y -> s*y + c, with s its sign and c its shift.
	So y -> s1*y + c1 followed by y -> s2*y + c2 gives y -> s1*s2*y + (s2*c1 + c2).
	*/
	static constexpr bool same_result(const FaceOperator& a1, const FaceOperator& a2, const FaceOperator& b1, const FaceOperator& b2){
		const int64_t den = std::lcm(
			std::lcm(int64_t{a1.den()}, int64_t{a2.den()}),
			std::lcm(int64_t{b1.den()}, int64_t{b2.den()}));
		const auto shift = [den](const FaceOperator& map){ // in units of 1/den
			return int64_t{map.num()} * (den / int64_t{map.den()});
		};
		const int64_t a = a2.sign() * shift(a1) + shift(a2);
		const int64_t b = b2.sign() * shift(b1) + shift(b2);
		return a1.sign() * a2.sign() == b1.sign() * b2.sign() && (a - b) % den == 0;
	}

	/*
	A shifted direction must be plainly periodic: going around it changes no other direction.
	Then a whole turn is the identity, so crossing a face and coming straight back returns to the same point.
	*/
	constexpr bool shifts_are_undone() const {
		bool undone = true;
		ndspan::for_each<ndspan::Fastest::Right>([&](size_t x, size_t side, size_t y){
			const bool shifted = table_[x][side][y].num() != 0;
			undone = undone && (!shifted || (all_identity(table_[y][0]) && all_identity(table_[y][1])));
		}, Dim, size_t{2}, Dim);
		return undone;
	}

	// Past a corner of x and y, crossing x first or y first must lead to the same point
	constexpr bool corners_agree() const {
		const Table& t = table_;
		const auto is_free_face = [this](size_t d, size_t side){
			return this->is_free(d, static_cast<Side>(side));
		};
		bool agree = true;
		// (sx, sy) are the sides of x and y that meet at the corner
		ndspan::for_each<ndspan::Fastest::Right>([&](size_t x, size_t y, size_t sx, size_t sy){
			if (y <= x || is_free_face(x, sx) || is_free_face(y, sy)){
				return; // the pair is checked once, and past a free face there is no second crossing to compare with
			}
			// The side of the second crossing: the opposite one, if the first crossing flipped it
			const size_t sx2 = t[y][sy][x].flip() ? 1 - sx : sx;
			const size_t sy2 = t[x][sx][y].flip() ? 1 - sy : sy;
			if (is_free_face(x, sx2) || is_free_face(y, sy2)){
				agree = false; // one order leaves the domain, the other does not
			}
			for (size_t d = 0; d < Dim; ++d){
				agree = agree && same_result(t[x][sx][d], t[y][sy2][d], t[y][sy][d], t[x][sx2][d]);
			}
		}, Dim, Dim, size_t{2}, size_t{2});
		return agree;
	}

	// Far along direction X, removes whole periods at once, instead of crossing the faces one by one
	template<typename T>
	[[gnu::always_inline]] constexpr void skip_periods(T& x, T xmin, T xmax, size_t direction) const {
		if (this->is_free(direction, Side::Lower) || this->is_free(direction, Side::Upper)){
			return; // nothing repeats
		}
		const T length = period_ * (xmax - xmin);
		if (x < xmin - length || x > xmax + length){
			using std::fmod; // a custom number type brings its own
			x = xmin + fmod(x - xmin, length);
		}
	}

	/*
	If x is past this face of direction X, and the face is glued, crosses it and returns true.
	Inlined, so that the compiler knows X and which maps apply, see resolve().
	*/
	template<Side side, typename T>
	[[gnu::always_inline]] constexpr bool cross(size_t X, std::array<T, Dim>& x, std::array<int8_t, Dim>& sign, const std::array<T, Dim>& xmin, const std::array<T, Dim>& xmax) const {
		constexpr bool lower = side == Side::Lower;
		const bool split = types[X] == DirectionType::Split;

		// If X is simply periodic, xmax is the same point as xmin, which stands for both. So xmax itself is already past it.
		// Not for other Bridges: where two of them flip each other, a corner would go back and forth forever
		const bool xmax_is_past = !lower && !split && all_identity(table_[X][static_cast<size_t>(side)]);

		const T depth = lower ? xmin[X] - x[X] : x[X] - xmax[X];
		if (!(depth > 0 || (depth == 0 && xmax_is_past)) || this->is_free(X, side)){
			return false;
		}

		// A Split comes back in through the same face, reversed. A Bridge comes in through the opposite one
		x[X] = lower == split ? xmin[X] + depth : xmax[X] - depth;
		sign[X] *= split ? -1 : 1;

		#pragma GCC unroll 8
		for (size_t y = 0; y < Dim; ++y){
			const FaceOperator& map = table_[X][static_cast<size_t>(side)][y]; // the identity for y = X
			x[y] = map.apply(x[y], xmin[y], xmax[y]);
			sign[y] *= map.sign();
		}
		return true;
	}

	std::array<DirectionType, Dim> types;
	Table table_{};

	// After this many domain lengths, along any direction without free faces, everything repeats: the position and the signs.
	// It takes 2 lengths to go back and forth between two self-glued faces. Flips cancel after 2 rounds, shifts after den()
	int64_t period_ = 4;
};


// ================================ Ready-made topologies ================================

namespace detail{

// What happens to the azimuth phi at a free face of a Split direction: nothing is glued there
inline constexpr AcrossSplitFace<DirectionType::Bridge> nothing{};

// The topo_type where all the directions have the same type
template<DirectionType Type, size_t... I>
constexpr topo_type<(static_cast<void>(I), Type)...> uniform(std::index_sequence<I...> /**/){
	return {};
}

} // namespace topo::detail


// A box where nothing is glued: every face is free
template<size_t Dim>
class FreeBox : public Topology<Dim>{
public:
	constexpr FreeBox() : Topology<Dim>(detail::uniform<DirectionType::Split>(std::make_index_sequence<Dim>{})) {}
};

// A box that is simply periodic in every direction. It has no free faces
template<size_t Dim>
class PeriodicBox : public Topology<Dim>{
public:
	constexpr PeriodicBox() : Topology<Dim>(detail::uniform<DirectionType::Bridge>(std::make_index_sequence<Dim>{})) {}
};


/*
(r, phi): a full disk.
    r:   the centre at r_min, which must be r = 0. Free at r_max.
    phi: periodic, over the full circle.
*/
class Disk : public Topology<2>{
	using Types = topo_type<DirectionType::Split, DirectionType::Bridge>;
public:
	constexpr Disk() : Topology(
		Types{},
		Types::Crossing<0>{ // crossing r: phi changes at the centre
			AcrossSplit<DirectionType::Bridge>{half_turn, detail::nothing}
		},
		Types::Crossing<1>{} // crossing phi: simply periodic
	) {}
};


/*
(r, phi, z): a solid cylinder.
    r:   the axis at r_min, which must be r = 0. Free at r_max.
    phi: periodic, over the full circle.
    z:   free at both ends.
*/
class Cylinder : public Topology<3>{
	using Types = topo_type<DirectionType::Split, DirectionType::Bridge, DirectionType::Split>;
public:
	constexpr Cylinder() : Topology(
		Types{},
		Types::Crossing<0>{ // crossing r: phi changes at the axis, z does not
			AcrossSplit<DirectionType::Bridge>{half_turn, detail::nothing},
			AcrossSplit<DirectionType::Split>{}
		},
		Types::Crossing<1>{}, // crossing phi: simply periodic
		Types::Crossing<2>{}  // crossing z: both faces are free
	) {}
};


/*
(r, phi, z): the space between two cylinders. The axis is not part of it, so no direction changes another one.
    r:   free at both ends.
    phi: periodic, over the full circle.
    z:   free at both ends.
*/
class CylindricalShell : public Topology<3>{
	using Types = topo_type<DirectionType::Split, DirectionType::Bridge, DirectionType::Split>;
public:
	constexpr CylindricalShell() : Topology(Types{}) {}
};


/*
(theta, phi): the surface of a sphere. It has no free faces.
    theta: a pole at both ends, which must be 0 and pi.
    phi:   periodic, over the full circle.
*/
class SphericalSurface : public Topology<2>{
	using Types = topo_type<DirectionType::Split, DirectionType::Bridge>;
public:
	constexpr SphericalSurface() : Topology(
		Types{},
		Types::Crossing<0>{ // crossing theta: phi changes at both poles
			AcrossSplit<DirectionType::Bridge>{half_turn, half_turn}
		},
		Types::Crossing<1>{} // crossing phi: simply periodic
	) {}
};


/*
(r, theta, phi): the space between two spheres. This is the topology of the BHAC grids.
    r:     free at both ends.
    theta: a pole at both ends, which must be 0 and pi.
    phi:   periodic, over the full circle.
*/
class SphericalShell : public Topology<3>{
	using Types = topo_type<DirectionType::Split, DirectionType::Split, DirectionType::Bridge>;
public:
	constexpr SphericalShell() : Topology(
		Types{},
		Types::Crossing<0>{}, // crossing r: both faces are free
		Types::Crossing<1>{   // crossing theta: phi changes at both poles, r does not
			AcrossSplit<DirectionType::Split>{},
			AcrossSplit<DirectionType::Bridge>{half_turn, half_turn}
		},
		Types::Crossing<2>{} // crossing phi: simply periodic
	) {}
};


// Creating them at compile time also checks that they are consistent
static_assert(FreeBox<3>{}.is_free(0, Side::Lower));
static_assert(!PeriodicBox<3>{}.is_free(0, Side::Lower));
static_assert(!Disk{}.is_free(0, Side::Lower) && Disk{}.is_free(0, Side::Upper));
static_assert(!Cylinder{}.is_free(0, Side::Lower) && Cylinder{}.is_free(0, Side::Upper));
static_assert(CylindricalShell{}.is_free(0, Side::Lower) && !CylindricalShell{}.is_free(1, Side::Lower));
static_assert(!SphericalSurface{}.is_free(0, Side::Lower) && !SphericalSurface{}.is_free(0, Side::Upper));
static_assert(SphericalShell{}.is_free(0, Side::Lower) && !SphericalShell{}.is_free(1, Side::Lower));

} // namespace topo