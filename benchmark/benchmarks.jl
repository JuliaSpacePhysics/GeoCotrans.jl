using BenchmarkTools
using Dates
using DimensionalData
using GeoCotrans
using OrdinaryDiffEqTsit5

const SUITE = BenchmarkGroup()

const T0 = DateTime(2021, 3, 28, 1)
const TIMES = DateTime(2021, 1, 1, 0, 0, 0) .+ Hour.(0:127)

const GEO_POS = GEO(1.0, 2.0, 3.0)
const GSM_POS = GSM(1.0, 2.0, 3.0)
const R_SPH = SphericalPoint(GEO, 1.0, deg2rad(45), deg2rad(45))
const R_GDZ = GeodeticPoint(60.39299, 5.32415)
const POS_TIME_MAJOR = rand(length(TIMES), 3)
const POS_COMPONENT_MAJOR = permutedims(POS_TIME_MAJOR)
const POS_DIMARRAY = DimArray(POS_TIME_MAJOR, (Ti(TIMES), Y(1:3)))

SUITE["transforms"] = BenchmarkGroup()
SUITE["transforms"]["scalar-direct"] = @benchmarkable GeoCotrans.gsm2sm($GSM_POS, $T0)
SUITE["transforms"]["scalar-chain"] = @benchmarkable GeoCotrans.geo2gsm($GEO_POS, $T0)
SUITE["transforms"]["batch-time-major"] = @benchmarkable GeoCotrans.geo2gsm($POS_TIME_MAJOR, $TIMES; dim = 1)
SUITE["transforms"]["batch-component-major"] = @benchmarkable GeoCotrans.geo2gsm($POS_COMPONENT_MAJOR, $TIMES; dim = 2)
SUITE["transforms"]["dimensionaldata"] = @benchmarkable GeoCotrans.geo2gsm($POS_DIMARRAY)

SUITE["igrf"] = BenchmarkGroup()
SUITE["igrf"]["scalar-spherical"] = @benchmarkable IGRF()($R_SPH, $T0)
SUITE["igrf"]["scalar-gdz"] = @benchmarkable IGRF()($R_GDZ, $T0)
SUITE["igrf"]["batch-time-major"] = @benchmarkable IGRF()($POS_TIME_MAJOR, $TIMES; from = (GEO, Cartesian3), dim = 1)
SUITE["igrf"]["batch-component-major"] = @benchmarkable IGRF()($POS_COMPONENT_MAJOR, $TIMES; from = (GEO, Cartesian3), dim = 2)

SUITE["mlt"] = BenchmarkGroup()
SUITE["mlt"]["scalar"] = @benchmarkable magnetic_local_time($GEO_POS, $T0)
SUITE["mlt"]["batch-time-major"] = @benchmarkable magnetic_local_time($POS_TIME_MAJOR, $TIMES; dim = 1, from = GEO)
SUITE["mlt"]["dimensionaldata"] = @benchmarkable magnetic_local_time($POS_DIMARRAY; from = GEO)

SUITE["trace"] = BenchmarkGroup()
SUITE["trace"]["igrf"] = @benchmarkable trace($(GEO(3.0, 0.0, 0.0)), $T0, $(Tsit5()))
SUITE["trace"]["find_magnetic_equator"] = @benchmarkable find_magnetic_equator($(GEO(3.0, 0.5, 1.2)), $T0, $(Tsit5()))
