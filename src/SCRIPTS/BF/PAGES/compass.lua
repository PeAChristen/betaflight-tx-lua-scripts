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
fields[#fields + 1] = { t = "FC declination",   x = x + indent, y = inc.y(lineSpacing), sp = x + sp, min = minDecl, max = maxDecl, vals = { 1, 2 }, scale = 10 }

-- The World Magnetic Model on the SD card, e.g. 2025 for WMM-2025
local function modelText()
    local D = assert(loadScript("COMPASS/declination.lua"))()
    local ok, err = D.readHeader()
    if ok then
        return string.match(D.model, "%d+$") or D.model
    end
    return err == "WMM.COF missing" and "missing" or "corrupt"
end

-- Live satellite count, so it is clear when "calc decl" can run
local T = assert(loadScript("COMPASS/telemetry.lua"))()
local hasSensor = getFieldInfo("Sats") ~= nil
local hint = { t = "" }

local function updateSats(self)
    local sats, lat = T.position()
    if not hasSensor then
        self.fields[2].value = "no data"
        hint.t = "No Sats sensor found"
    elseif lat then
        self.fields[2].value = math.floor(sats) .. " OK"
        hint.t = "calc decl: set from GPS"
    else
        self.fields[2].value = math.floor(sats) .. " of " .. T.minSats
        hint.t = "calc decl: wait for GPS"
    end
end

fields[#fields + 1] = { t = "Satellites", x = x + indent, y = inc.y(lineSpacing), sp = x + sp, value = "---", ro = true, upd = updateSats }
fields[#fields + 1] = { t = "WMM model", x = x + indent, y = inc.y(lineSpacing), sp = x + sp, value = modelText(), ro = true }
collectgarbage()
labels[#labels + 1] = { t = "Hold [ENTER] for menu:", x = x, y = inc.y(lineSpacing) }
hint.x, hint.y = x + indent, inc.y(lineSpacing)
labels[#labels + 1] = hint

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
