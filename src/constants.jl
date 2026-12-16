"IGRF reference Earth radius in km (`6371.2`)."
const RE = 6371.2
const R🜨 = RE

const EARTH_A = 6378.1370             # semi-major axis in km
const EARTH_F = 1.0 / 298.257223563     # flattening
const EARTH_B = EARTH_A * (1.0 - EARTH_F)  # semi-minor axis
const EARTH_A2 = EARTH_A * EARTH_A
const EARTH_B2 = EARTH_B * EARTH_B
