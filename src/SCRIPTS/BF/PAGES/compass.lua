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
