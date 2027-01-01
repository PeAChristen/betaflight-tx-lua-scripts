-- COMPASS/declination.lua
-- Magnetic declination from WMM.COF, computed while the file is streamed.
-- Each step() reads or evaluates a small piece, so it is safe in a background script.
-- Works on Lua 5.2 (EdgeTX <= 2.10) and Lua 5.3 with 32-bit floats (EdgeTX >= 2.11).
--
--   local D = assert(loadScript("COMPASS/declination.lua"))()
--   D.readHeader()                       -> true | nil, err   (sets D.epoch, D.model, D.validTo)
--   D.checkDate({ year, mon, day })       -> "ok" | "expired" | "clock", decimal year to use
--   D.start(lat, lon, alt_m, year)       -> true | nil, err
--   D.step()                             -> nil (busy) | degrees | false, err
--   D.stop()                             -> abort and release memory
--   D.encode(deg, apiVersion)            -> lo, hi   (payload for MSP_SET_COMPASS_CONFIG)
--   D.decode(lo, hi)                     -> degrees  (reply from MSP_COMPASS_CONFIG)
--   D.diff(a, b)                         -> absolute difference in degrees

local WMM_PATH = "/SCRIPTS/BF/COMPASS/WMM.COF"
local MAX_DEGREE = 12
local VALID_YEARS = 5
local CHUNK = 128          -- bytes per read
local TERMS_PER_STEP = 2   -- coefficient rows per step()

local sqrt, sin, cos, rad, deg = math.sqrt, math.sin, math.cos, math.rad, math.deg
local atan2 = math.atan2 or math.atan

local D = { epoch = nil, model = nil }
local job = nil

local function readLine(j)
    -- returns a line, nil when more data is needed, false at end of file
    local e = string.find(j.buf, "\n", 1, true)
    if e then
        local line = string.sub(j.buf, 1, e - 1)
        j.buf = string.sub(j.buf, e + 1)
        return line
    end
    if j.eof then
        local line = j.buf
        j.buf = ""
        return line ~= "" and line
    end
    local data = io.read(j.file, CHUNK)
    if not data or #data == 0 then
        j.eof = true
    else
        j.buf = j.buf .. data
    end
    return nil
end

local function parseHeader(line)
    local epoch, model = string.match(line, "^%s*(%d%d%d%d%.?%d*)%s+(%S+)")
    epoch = tonumber(epoch)
    if not epoch then
        return nil, "WMM.COF corrupt"
    end
    D.epoch, D.model = epoch, model
    D.validTo = math.ceil(epoch + VALID_YEARS) - 1   -- last full year
    return true
end

local function open()
    local f = io.open(WMM_PATH, "r")
    if not f then
        return nil, "WMM.COF missing"
    end
    return { file = f, buf = "", eof = false }
end

function D.readHeader()
    local j, err = open()
    if not j then
        return nil, err
    end
    local line
    repeat
        line = readLine(j)
    until line ~= nil
    io.close(j.file)
    if not line then
        return nil, "WMM.COF corrupt"
    end
    return parseHeader(line)
end

local function decimalYear(t)
    local cum = { 0, 31, 59, 90, 120, 151, 181, 212, 243, 273, 304, 334 }
    return t.year + (cum[t.mon] + t.day - 1) / 365.25
end

function D.checkDate(t)
    local valid = t.year >= D.epoch and t.year < D.epoch + 50
        and t.mon >= 1 and t.mon <= 12 and t.day >= 1 and t.day <= 31
    local year = valid and decimalYear(t)
    if not year then
        -- the clock is not set: the middle of the model period is the best guess
        return "clock", D.epoch + VALID_YEARS / 2
    elseif year >= D.epoch + VALID_YEARS then
        return "expired", year
    end
    return "ok", year
end

function D.stop()
    if job then
        io.close(job.file)
        job = nil
        collectgarbage()
    end
end

function D.start(lat, lon, alt, year)
    D.stop()
    local j, err = open()
    if not j then
        return nil, err
    end

    -- declination is undefined at the poles
    if lat > 89.9 then lat = 89.9 elseif lat < -89.9 then lat = -89.9 end

    -- geodetic (WGS84) to geocentric spherical, in km
    local a, e2 = 6378.137, 0.00669437999
    local h = alt / 1000
    local sl, cl = sin(rad(lat)), cos(rad(lat))
    local n = a / sqrt(1 - e2 * sl * sl)
    local p = (n + h) * cl
    local z = (n * (1 - e2) + h) * sl
    local r = sqrt(p * p + z * z)

    j.ct, j.st = z / r, p / r                     -- cos/sin of colatitude
    j.ca = cl * j.st + sl * j.ct                  -- cos/sin of geodetic - geocentric latitude
    j.sa = sl * j.st - cl * j.ct
    j.slon, j.clon = sin(rad(lon)), cos(rad(lon))
    j.sm, j.cm = 0, 1                             -- sin/cos(m * lon)
    j.ratio = 6371.2 / r
    j.ar = j.ratio * j.ratio
    j.year = year
    j.n, j.m = 1, 0                               -- next expected row
    j.p1, j.p2, j.d1, j.d2 = { [0] = 1 }, {}, { [0] = 0 }, {}   -- Legendre rows n-1 and n-2
    j.br, j.bt, j.bp = 0, 0, 0
    job = j
    return true
end

local function addTerm(j, g, h)
    local n, m = j.n, j.m
    local p1, p2, d1, d2 = j.p1, j.p2, j.d1, j.d2
    local ct, st = j.ct, j.st
    local p, d

    if m == 0 then
        j.ar = j.ar * j.ratio
        j.sm, j.cm = 0, 1
    else
        j.sm, j.cm = j.sm * j.clon + j.cm * j.slon, j.cm * j.clon - j.sm * j.slon
    end

    -- Schmidt semi-normalised Legendre functions and their derivatives
    if n == m then
        local k = n == 1 and 1 or sqrt((2 * n - 1) / (2 * n))
        local pp, dd = p1[0], d1[0]
        if m > 0 then
            pp, dd = p2[m - 1], d2[m - 1]         -- row n-1, already shifted down
        end
        p = k * st * pp
        d = k * (st * dd + ct * pp)
    else
        local k1 = 2 * n - 1
        local k2 = sqrt((n - 1) * (n - 1) - m * m)
        local k3 = sqrt(n * n - m * m)
        p = (k1 * ct * p1[m] - k2 * (p2[m] or 0)) / k3
        d = (k1 * (ct * d1[m] - st * p1[m]) - k2 * (d2[m] or 0)) / k3
    end
    p2[m], d2[m] = p1[m], d1[m]
    p1[m], d1[m] = p, d

    local t1 = g * j.cm + h * j.sm
    local t2 = g * j.sm - h * j.cm
    j.bt = j.bt - j.ar * t1 * d
    j.bp = j.bp + j.ar * m * t2 * p
    j.br = j.br + j.ar * (n + 1) * t1 * p

    if m == n then
        j.n, j.m = n + 1, 0
    else
        j.m = m + 1
    end
end

local function fail(err)
    D.stop()
    return false, err
end

function D.step()
    local j = job
    if not j then
        return false, "Not started"
    end
    for _ = 1, TERMS_PER_STEP do
        local line = readLine(j)
        if line == nil then
            return nil
        elseif line == false then
            return fail("WMM.COF corrupt")
        end

        if not j.dt then
            local ok, err = parseHeader(line)
            if not ok then
                return fail(err)
            end
            j.dt = j.year - D.epoch
        else
            local n, m, g, h, gd, hd = string.match(line,
                "^%s*(%d+)%s+(%d+)%s+(%-?[%d%.]+)%s+(%-?[%d%.]+)%s+(%-?[%d%.]+)%s+(%-?[%d%.]+)")
            n, m, g, h, gd, hd = tonumber(n), tonumber(m), tonumber(g), tonumber(h), tonumber(gd), tonumber(hd)
            if n ~= j.n or m ~= j.m or not (g and h and gd and hd) then
                return fail("WMM.COF corrupt")
            end
            addTerm(j, g + gd * j.dt, h + hd * j.dt)
            if j.n > MAX_DEGREE then
                local x = -j.bt * j.ca - j.br * j.sa
                local y = j.bp / j.st
                D.stop()
                return deg(atan2(y, x))
            end
        end
    end
    return nil
end

function D.encode(decl, apiVersion)
    local v = math.floor(decl * 10 + 0.5)         -- FC unit is 0.1 degree
    if v < 0 then
        -- Betaflight 4.5 and older store 0..3599, later versions are signed
        v = v + (apiVersion < 1.47 and 3600 or 65536)
    end
    return bit32.band(v, 0xFF), bit32.rshift(v, 8)
end

function D.decode(lo, hi)
    local v = lo + hi * 256
    if v >= 32768 then
        v = v - 65536
    elseif v > 1800 then
        v = v - 3600
    end
    return v / 10
end

function D.diff(a, b)
    local d = (a - b) % 360
    return d > 180 and 360 - d or d
end

return D
