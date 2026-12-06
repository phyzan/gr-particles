#pragma once

#include "input/init.hpp"
#include "interp/BhacInterp.hpp"
#include <ostream>
#include <vector>
#include <array>
#include "real.hpp"

std::ostream& write_log(std::ostream& out, const oct::bhac::DatFileReader& reader, const InParams& params);

std::ostream& write_trajectory(std::ostream& os, const std::vector<std::array<Real, 3>>& x);

std::ostream& write_header(std::ostream& os, const InParams& params, const oct::bhac::DatFileReader& reader);