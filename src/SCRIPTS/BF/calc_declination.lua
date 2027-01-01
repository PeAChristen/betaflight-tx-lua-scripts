-- Calculates the magnetic declination for the current GPS position and saves it
-- to the FC. Runs as the init step of CONFIRM/declination.lua, one frame at a time.

local D = assert(loadScript("COMPASS/declination.lua"))()
local T = assert(loadScript("COMPASS/telemetry.lua"))()
local fc = assert(loadScript("COMPASS/fc.lua"))()

local GPS_TIMEOUT = 1500 -- 15 s, the init screen cannot be cancelled
local HOLD = 300         -- each result message stays for 3 s

local returnTable = { f = nil, t = "Checking GPS..." }

local stage, startTS
local lat, lon, alt
local warning
local request, lo, hi, old, new

-- messages shown one after another before returning to the menu
-- (the table library does not exist on black and white radios)
local messages, shownTS, shown

local function finish(text)
    D.stop()
    messages = { text, warning }
    shown = 1
    shownTS = getTime()
    returnTable.t = text
end

local function showMessages()
    if shownTS + HOLD >= getTime() then
        return false
    end
    shown = shown + 1
    if not messages[shown] then
        return true
    end
    returnTable.t = messages[shown]
    shownTS = getTime()
    return false
end

local stages = {}

function stages.start()
    startTS = getTime()
    local ok, err = D.readHeader()
    if not ok then
        return finish(err)
    end
    stage = stages.gps
end

function stages.gps()
    local sats
    sats, lat, lon, alt = T.position()
    if lat then
        returnTable.t = "Reading GPS time..."
        request = fc.time()
        stage = stages.time
    elseif startTS + GPS_TIMEOUT < getTime() then
        finish("No GPS fix (" .. math.floor(sats) .. " sats)")
    else
        returnTable.t = "GPS: " .. math.floor(sats) .. " of " .. T.minSats .. " sats"
    end
end

-- GPS time from the FC first, then the radio clock, then the middle of the
-- WMM period
function stages.time()
    local reply = request()
    if reply == nil then
        return
    end
    local state, year
    if reply and #reply >= 4 then
        state, year = D.checkDate({ year = reply[1] + reply[2] * 256, mon = reply[3], day = reply[4] })
    end
    if not state or state == "clock" then
        state, year = D.checkDate(getDateTime())
    end
    if state == "expired" then
        warning = "WMM.COF is outdated"
    elseif state == "clock" then
        warning = "Date is unknown!"
    end
    local ok, err = D.start(lat, lon, alt, year)
    if not ok then
        return finish(err)
    end
    returnTable.t = "Calculating..."
    stage = stages.calculate
end

function stages.calculate()
    local result, err = D.step()
    if result then
        lo, hi = D.encode(result, apiVersion)
        new = D.decode(lo, hi)
        returnTable.t = "Reading FC..."
        request = fc.read()
        stage = stages.read
    elseif result == false then
        finish(err)
    end
end

function stages.read()
    local reply = request()
    if reply == nil then
        return
    elseif not reply or not reply[2] then
        return finish("No reply from FC")
    end
    old = D.decode(reply[1], reply[2])
    if reply[1] == lo and reply[2] == hi then
        return finish(string.format("No change: %.1f", new))
    end
    returnTable.t = string.format("Saving %.1f...", new)
    request = fc.save(lo, hi)
    stage = stages.save
end

function stages.save()
    local reply = request()
    if reply == nil then
        return
    elseif reply and reply[1] == lo and reply[2] == hi then
        finish(string.format("Saved %.1f -> %.1f", old, new))
    else
        finish("Save failed!")
    end
end

stage = stages.start

function returnTable.f()
    if messages then
        return showMessages()
    end
    if T.armed() then
        finish("Disarm first!")
        return false
    end
    stage()
    return false
end

return returnTable
