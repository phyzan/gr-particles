#pragma once

#include "BhacLoader.hpp"


class BhacInterpolator : public BhacGridLoader{
    using Base = BhacGridLoader;
public:
    BhacInterpolator(
        const std::string& datfile,
        const std::string& parfile)
            : Base(datfile, parfile,
                {"rho", "p",
                "u1", "u2", "u3",
                "e1", "e2", "e3",}, {})
    {
        
    }

};