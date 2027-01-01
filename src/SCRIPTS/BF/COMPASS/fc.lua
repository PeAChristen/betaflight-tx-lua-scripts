-- Runs a list of MSP requests in order, resending each until it is answered.
--   local request = fc.time(), fc.read() or fc.save(lo, hi)
--   request() -> nil (busy) | reply of the last request | false (gave up)

local MSP_COMPASS_CONFIG = 133
local MSP_SET_COMPASS_CONFIG = 224
local MSP_EEPROM_WRITE = 250
local MSP_RTC = 247
local MAX_TRIES = 4

local function sequence(list)
    local i, tries, lastTS = 1, 0, 0
    return function()
        local cmd, payload = list[i][1], list[i][2]
        if tries == 0 or lastTS + protocol.saveTimeout < getTime() then
            if tries >= MAX_TRIES then
                mspClearTxQ()
                return false
            end
            if payload then
                protocol.mspWrite(cmd, payload)
            else
                protocol.mspRead(cmd)
            end
            tries = tries + 1
            lastTS = getTime()
        end
        mspProcessTxQ()
        local reply, buf, err = mspPollReply()
        -- A refused request (EEPROM write while armed) is resent, then given up
        if reply == cmd and not err then
            if i == #list then
                return buf
            end
            i = i + 1
            tries = 0
        end
        return nil
    end
end

return {
    -- The FC sets its clock from GPS. The reply is empty until it has the time.
    time = function()
        return sequence({ { MSP_RTC } })
    end,
    read = function()
        return sequence({ { MSP_COMPASS_CONFIG } })
    end,
    -- The FC applies a new declination when the EEPROM is written. The final
    -- read returns what it actually stored.
    save = function(lo, hi)
        return sequence({ { MSP_SET_COMPASS_CONFIG, { lo, hi } }, { MSP_EEPROM_WRITE }, { MSP_COMPASS_CONFIG } })
    end,
}
