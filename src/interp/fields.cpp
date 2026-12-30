#include <algorithm>

#include "fields.hpp"


// ============================= NameList =============================

void NameList::add_name(std::string name){
    if (var_map_.contains(name)){
        throw DublicateFieldError("Duplicate field name '" + name + "'");
    }
    var_map_.emplace(name, this->size());
    names_.push_back(std::move(name));
}

size_t NameList::get_idx(std::string_view name) const {
    auto it = var_map_.find(name);
    if (it == var_map_.end()){
        throw std::out_of_range("Unknown variable: " + std::string(name));
    }
    return it->second;
}


// ============================= FieldPool ============================

void FieldPool::add_field(std::string name, IndexType index_type){
    // The names must be unique across all groups, not only within the group of `index_type`
    if (std::ranges::find(names_, name) != names_.end()){
        throw DublicateFieldError("Duplicate field name '" + name + "'");
    }
    auto pos = std::ranges::find(index_types_, index_type);
    if (pos == index_types_.end()){
        pos = index_types_.emplace(index_types_.end(), index_type); // The constructor validates the index type
        glob_idx_.emplace_back();
        field_maps_.emplace_back();
    }
    const size_t group_idx = pos - index_types_.begin();
    field_maps_[group_idx].add_name(name);
    glob_idx_[group_idx].push_back(names_.size());
    names_.push_back(std::move(name));
}
