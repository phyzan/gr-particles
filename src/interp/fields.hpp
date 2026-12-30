#pragma once

#include <cassert>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>

#include <amr/blocktree.hpp>


using IndexType = oct::IndexType<3>;


using StringList = std::vector<std::string>;


class DublicateFieldError : public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};


class NameList{
public:

    NameList() = default;

    size_t size() const { return names_.size(); }

    const StringList& names() const {return names_;}

    void add_name(std::string name);

    size_t get_idx(std::string_view name) const;

private:
    struct StringHash {
        using is_transparent = void;   // enables heterogeneous lookup
        size_t operator()(std::string_view sv) const noexcept {
            return std::hash<std::string_view>{}(sv);
        }
    };

    using StringMap = std::unordered_map<std::string, size_t, StringHash, std::equal_to<>>;

    StringMap var_map_; // local_map[name] = idx, the idx-th name added
    StringList names_; // names[idx] = str, the reverse map
};


class FieldPool{
public:
    FieldPool() = default;

    // Adds a field to the group of its index type (creating the group if needed), with the next global index
    // Throws, leaving the fields unchanged, if `name` exists in any group
    void add_field(std::string name, IndexType index_type);
    
    // call(IndexType, NameList, const std::vector<size_t>& global_order_per_field, extra_per_index_type_containers)
    template<typename Callable, typename... PerIndexType>
    void per_index_type(Callable&& call, PerIndexType&&... array) const {
        for (size_t i = 0; i < field_maps_.size(); ++i){
            call(index_types_[i], field_maps_[i], glob_idx_[i], array[i]...);
        }
    }

    size_t size() const { return names_.size(); }

    const StringList& names() const { return names_; }
    
private:
    // ------- Data per index type -------
    std::vector<IndexType> index_types_;
    std::vector<NameList> field_maps_;
    std::vector<std::vector<size_t>> glob_idx_; // glob_idx_[index_type][local_idx] = global_idx

    // --------- Register-order dependent data from all index types --------
    StringList names_; // All fields from all index types, in the order they were added
};
