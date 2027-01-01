local template = assert(loadScript(radio.template))()
local margin = template.margin
local indent = template.indent
local lineSpacing = template.lineSpacing
local tableSpacing = template.tableSpacing
local sp = template.listSpacing.field
local yMinLim = radio.yMinLimit
local x = margin
local y = yMinLim - lineSpacing
local inc = { x = function(val) x = x + val return x end, y = function(val) y = y + val return y end }
local labels = {}
local fields = {}

-- Betaflight 4.5 and older store 0..359.9 degrees, later versions are signed
local minDecl, maxDecl = -300, 300
if apiVersion < 1.47 then
    minDecl, maxDecl = 0, 3599
end

labels[#labels + 1] = { t = "Compass Settings", x = x,          y = inc.y(lineSpacing) }
fields[#fields + 1] = { t = "Declination",      x = x + indent, y = inc.y(lineSpacing), sp = x + sp, min = minDecl, max = maxDecl, vals = { 1, 2 }, scale = 10 }

-- The World Magnetic Model on the SD card, e.g. 2025 for WMM-2025
local function modelText()
    local D = assert(loadScript("COMPASS/declination.lua"))()
    local ok, err = D.readHeader()
    if ok then
        return string.match(D.model, "%d+$") or D.model
    end
    return err == "WMM.COF missing" and "missing" or "corrupt"
end

-- Live satellite count, so it is clear when "calc decl" can run. The text is
-- looked up whenever a renderer reads it, so every UI stays up to date.
local T = assert(loadScript("COMPASS/telemetry.lua"))()
local hasSensor = getFieldInfo("Sats") ~= nil

local function live(item, key, read)
    return setmetatable(item, {
        __index = function(_, k)
            if k == key then
                return read()
            end
        end,
    })
end

local function satsText()
    if not hasSensor then
        return "no data"
    end
    local sats, lat = T.position()
    return math.floor(sats) .. (lat and " OK" or " of " .. T.minSats)
end

local function hintText()
    if not hasSensor then
        return "No Sats sensor found"
    end
    local _, lat = T.position()
    return lat and "calc decl: set from GPS" or "calc decl: wait for GPS"
end

fields[#fields + 1] = live({ t = "Satellites", x = x + indent, y = inc.y(lineSpacing), sp = x + sp, ro = true }, "value", satsText)
if radio.highRes then
    -- an extra row would push the button off a 272 pixel high screen
    labels[1].t = "Compass Settings (WMM " .. modelText() .. ")"
else
    fields[#fields + 1] = { t = "WMM model", x = x + indent, y = inc.y(lineSpacing), sp = x + sp, value = modelText(), ro = true }
end
collectgarbage()

-- The colour UIs have a button on the page instead of the menu
if not radio.highRes then
    labels[#labels + 1] = { t = "Hold [ENTER] for menu:", x = x, y = inc.y(lineSpacing) }
    labels[#labels + 1] = live({ x = x + indent, y = inc.y(lineSpacing) }, "t", hintText)
end

return {
   read        = 133, -- MSP_COMPASS_CONFIG
   write       = 224, -- MSP_SET_COMPASS_CONFIG
   title       = "Compass",
   reboot      = false,
   eepromWrite = true,
   minBytes    = 2,
   labels      = labels,
   fields      = fields,
   actions     = function()
      return { { t = "calc decl", title = "Calculate from GPS", confirm = "CONFIRM/declination.lua" } }
   end,
}
