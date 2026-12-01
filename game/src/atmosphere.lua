-- Standard-atmosphere constants from crates/openballistics/src/atmosphere.rs
-- (USSA_T0 and the first USSA_LAYERS entry) and src/units.rs.
-- Stations are specified in geopotential metres within the first layer.
local M = {}
function M.temperature(elevation)
    return 288.15 - 0.0065 * elevation - 273.15
end
return M
