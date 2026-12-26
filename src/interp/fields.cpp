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

void FieldPool::add_field(std::string name, IndexType topology){
    // The names must be unique across all groups, not only within the group of `topology`
    if (std::ranges::find(names_, name) != names_.end()){
        throw DublicateFieldError("Duplicate field name '" + name + "'");
    }
    auto tp = std::ranges::find(index_types_, topology);
    if (tp == index_types_.end()){
        tp = index_types_.emplace(index_types_.end(), topology); // The constructor validates the topology
        glob_idx_.emplace_back();
        field_maps_.emplace_back();
    }
    const size_t tp_idx = tp - index_types_.begin();
    field_maps_[tp_idx].add_name(name);
    glob_idx_[tp_idx].push_back(names_.size());
    names_.push_back(std::move(name));
}
