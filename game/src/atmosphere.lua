-- OpenBallistics standard atmosphere, first layer only. Each station is within
-- this layer and its elevation is specified in geopotential metres.
local Atmosphere = {}
local baseK, lapse = 288.15, -0.0065
local exponent = -9.80665 * 28.9644 / (8314.32 * lapse)

function Atmosphere.temperature(elevation)
    return baseK + lapse * elevation - 273.15
end

function Atmosphere.pressure(elevation)
    return 1013.25 * ((baseK + lapse * elevation) / baseK) ^ exponent
end

return Atmosphere
