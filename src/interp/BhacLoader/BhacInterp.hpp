#pragma once

#include "BhacLoader.hpp"


class BhacInterpolator : public BhacGridLoader{
    using Base = BhacGridLoader;
public:
    BhacInterpolator(
        const std::string& datfile,
        const std::string& parfile)
            : Base(datfile, parfile,
                {{.name="rho", .topology={0, 0, 0}},
                 {.name="p", .topology={0, 0, 0}},
                 {.name="u1", .topology={0, 0, 0}},
                 {.name="u2", .topology={0, 0, 0}},
                 {.name="u3", .topology={0, 0, 0}},
                 {.name="e1", .topology={0, 0, 0}},
                 {.name="e2", .topology={0, 0, 0}},
                 {.name="e3", .topology={0, 0, 0}},})
    {

    }

};