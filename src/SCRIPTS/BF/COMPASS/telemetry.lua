-- Position and arming state from the telemetry sensors sent by Betaflight.
-- The sensors must have been discovered on the model's telemetry page.

local MIN_SATS = 6

local T = { minSats = MIN_SATS }

-- returns number of satellites, lat, lon, altitude (m). lat is nil until the fix is usable.
function T.position()
    if getRSSI() == 0 then
        return 0
    end
    local sats = getValue("Sats")
    local gps = getValue("GPS")
    local alt = getValue("Alt")
    sats = type(sats) == "number" and sats or 0
    alt = type(alt) == "number" and alt or 0
    if sats < MIN_SATS or type(gps) ~= "table" or not gps.lat or not gps.lon
        or (gps.lat == 0 and gps.lon == 0) then
        return sats
    end
    return sats, gps.lat, gps.lon, alt
end

-- returns true, false, or nil when the flight mode sensor is missing
function T.armed()
    local fm = getValue("FM")
    if type(fm) ~= "string" or fm == "" then
        return nil
    end
    -- Betaflight appends '*', '!' or '?' while disarmed. "!FS!" is failsafe, not a suffix.
    local last = string.sub(fm, -1)
    return fm == "!FS!" or not (last == "*" or last == "!" or last == "?")
end

return T
