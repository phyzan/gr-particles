#pragma once

#include <ndspan/ndspan.hpp>
#include <string>
#include <vector>
#include <xdiff/xdiff.hpp>

// Lets clang warn when a returned view outlives the object it points into. Other compilers ignore it.
#ifdef __has_cpp_attribute
#  if __has_cpp_attribute(clang::lifetimebound)
#    define LIFETIMEBOUND [[clang::lifetimebound]]
#  endif
#endif
#ifndef LIFETIMEBOUND
#  define LIFETIMEBOUND
#endif


namespace oct{

using Real = double;

// e.g. (0, 0, 0) for cell-centered
//      (1, 0, 0) for face-centered in the x-direction
// Name stolen from AMReX
class IndexType{
public:
    IndexType(uint8_t x, uint8_t y, uint8_t z) : data_{x, y, z} {
        assert((x == 0 || x == 1) && "Index-type in the x-direction is invalid");
        assert((y == 0 || y == 1) && "Index-type in the y-direction is invalid");
        assert((z == 0 || z == 1) && "Index-type in the z-direction is invalid");
    }

    uint8_t operator[](const auto d) const {
        return data_[d];
    }

    uint8_t& operator[](const auto d) {
        return data_[d];
    }

    bool operator==(const IndexType&) const = default;

private:
    std::array<uint8_t, 3> data_;
};

using StringList = std::vector<std::string>;

XDIFF_USING_MATH

using ndspan::for_each, ndspan::Fastest;

// Allow compile time sizes
using ndspan::CArray2D, ndspan::FArray2D, ndspan::CView2D, ndspan::FView2D;

// ========== For large dynamic-size arrays ==========

// -------- Array aliases --------
template<typename T>
using FArray3D = ndspan::FArrayND<T, 3>;

template<typename T>
using FArray4D = ndspan::FArrayND<T, 4>;

template<typename T>
using FArray5D = ndspan::FArrayND<T, 5>;

// -------- View aliases ---------
template<typename T>
using FView3D = ndspan::FView3D<T, 0, 0, 0>;

template<typename T>
using FView4D = ndspan::FView4D<T, 0, 0, 0, 0>;

template<typename T>
using FView5D = ndspan::FView5D<T, 0, 0, 0, 0, 0>;


namespace detail{
struct StringHash {
    using is_transparent = void;   // enables heterogeneous lookup
    size_t operator()(std::string_view sv) const noexcept;
};

using StringMap = std::unordered_map<std::string, size_t, StringHash, std::equal_to<>>;
} // namespace oct::detail


class DublicateFieldError : public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};

class NameList{
public:

    NameList() = default;

    size_t size() const {
        return names_.size();
    }

    const StringList& names() const {return names_;}

    void add_name(std::string name){
        if (var_map_.contains(name)){
            throw DublicateFieldError("Duplicate field name '" + name + "'");
        }
        var_map_.emplace(name, this->size());
        names_.push_back(std::move(name));
    }

    size_t get_idx(std::string_view name) const {
        auto it = var_map_.find(name);
        if (it == var_map_.end()){
            throw std::out_of_range("Unknown variable: " + std::string(name));
        }
        return it->second;
    }

private:
    detail::StringMap var_map_; // local_map[name] = idx, the idx-th name added
    StringList names_; // names[idx] = str, the reverse map
};

} // namespace oct