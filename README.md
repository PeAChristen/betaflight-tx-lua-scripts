> **This is an unofficial fork of the [Betaflight TX Lua scripts](https://github.com/betaflight/betaflight-tx-lua-scripts), based on unreleased development code.** It adds magnetic declination calculated from GPS, see [Magnetic declination](#magnetic-declination). The official releases do not contain this. To use it, [build from source](#building-from-source).
>
> **Use at your own risk.** This branch has only been tested in simulation, not on a real radio. See the [disclaimer](#disclaimer).

![BF lua logo light mode](docs/assets/images/bf_lua_logo_light_mode.png#gh-light-mode-only)
![BF lua logo dark mode](docs/assets/images/bf_lua_logo_dark_mode.png#gh-dark-mode-only)

 [![Latest version](https://img.shields.io/github/v/release/betaflight/betaflight-tx-lua-scripts)](https://github.com/betaflight/betaflight-tx-lua-scripts/releases) [![Build](https://img.shields.io/github/actions/workflow/status/betaflight/betaflight-tx-lua-scripts/nightly.yml?branch=master)](https://github.com/betaflight/betaflight-tx-lua-scripts/actions/workflows/nightly.yml) [![Open in GitHub Codespaces](https://img.shields.io/badge/Codespaces-Open-181717?logo=github)](https://codespaces.new/betaflight/betaflight-tx-lua-scripts) [![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)

## Requirements

- Betaflight - As a best practice, it is recommended to use the most recent stable release of Betaflight to obtain the best possible results;
- Telemetry - Telemetry has to be enabled in Betaflight Receiver tab and supported by the TX / RX for the scripts to be able to communicate with the flight controller;
- OpenTX - 2.3.12 or newer;
- EdgeTX - 2.4.0 or newer;
- ExpressLRS - 2.0.1 or newer;
- TBS Crossfire/Tracer TX / RX - v2.11 or newer;
- FrSky TX / RX with support for SmartPort - While most receivers with SmartPort support work fine, it is recommended to update the receiver to the most recent firmware version to correct any known bugs in telemetry.
- ImmersionRC Ghost RX module - Latest firmware and module set to RF Mode "Race250" - see (Ghost receiver manual pg 36-38) (Other RF Modes have issues or do not have telemetry to allow Betaflight LUA to work).
- Baud rate - Set to 400K in EdgeTX/OpenTX for Crossfire, Tracer, ExpressLRS.

## Installing

**!! IMPORTANT: DON'T COPY THE CONTENTS OF THIS REPOSITORY ONTO YOUR SDCARD !!**

Download a zip file containing the latest version from the [releases page](https://github.com/betaflight/betaflight-tx-lua-scripts/releases).

Unzip the files from the link above and drag the contents of the `obj` folder to your radios SD card. If you do this correctly, the `SCRIPTS` directory will merge with your existing directories, placing the scripts in their appropriate paths.  You will know if you did this correctly if the `bf.lua` file shows up in your `/SCRIPTS/TOOLS` directory.

![Install](docs/assets/images/install.gif)

## How to use

Navigate to the TOOLS menu in OpenTX, select "Betaflight setup" or "Betaflight CMS" and press the [ENTER] button. The first time the script is launched after a clean install or upgrade it will go through it's compile procedure and exit back to the TOOLS menu when it's done.

### Betaflight setup

The "Betaflight setup" script lets you configure Betaflight through the MSP protocol.

<kbd>![Betaflight setup](docs/assets/images/how_to_use.gif)</kbd>

On a colour radio running EdgeTX 2.11.7 / 2.12.1 or newer the script defaults to
the radio's own LVGL widgets — dropdowns, toggles and number editors in a standard
EdgeTX page, with page navigation in the header. Everything else is the same
script: the same settings, the same pages, the same protocol.

A Betaflight Configurator-style Touch UI (`ui/touch_cfg.lua`) is also available
for EdgeTX 2.5.0+ colour radios (scaled across 320x240, 320x480, 480x272,
480x320 and 800x480 screens):

- **EdgeTX 2.11.7 / 2.12.1 or newer (LVGL-capable)**: LVGL stays the default.
  Select **Switch to Touch UI (reopen)** at the bottom of the main menu to switch
  to the Touch UI (saved in `/SCRIPTS/BF/ui.cfg`), or switch back to LVGL from
  the `...` Settings button in the Touch UI header.
- **EdgeTX 2.5.0 to 2.11.6 / 2.12.0 (colour, non-LVGL)**: The Touch UI is enabled
  automatically. Write `lcd` to `/SCRIPTS/BF/ui.cfg` to keep the classic layout.
- **EdgeTX 2.4.0, OpenTX colour radios, and every monochrome radio**: Keep the
  classic `ui/lcd.lua` layout they have always had.

<kbd>![Main menu](screenshots/tool_mainmenu.png)</kbd>
<kbd>![Settings page](screenshots/tool_page.png)</kbd>

#### Controls

Monochrome radios, OpenTX colour radios, and EdgeTX 2.4.0 colour radios:

- [+] / [-] / [ROTARY ENCODER] - Used to navigate.
- [PAGE] - Press to move to the next page. Long press to move to the previous page.
- [ENTER] - Press to access the selected element. Long press to open the function menu.
- [EXIT] - Press to go back or exit the script.

Colour radios on EdgeTX 2.11.7 / 2.12.1 or newer:

- [ROTARY ENCODER] - Move between controls. Press [ENTER] to edit one, and again to accept.
- [PAGE] - Move to the next or previous page. The header's arrow buttons do the same.
- [EXIT] - Go back, or exit the script from the main menu.

Colour radios using the Touch UI (EdgeTX 2.5.0+ non-LVGL, or selected on LVGL-capable EdgeTX):

- Touch any card, slider, tab, or button directly; drag vertically to scroll.
- [ROTARY ENCODER] - Move focus between controls. Press [ENTER] to edit or confirm.
- [PAGE] - Move to the next or previous page / category.
- [EXIT] - Cancel an open editor/dialog, return to Setup 3D, or exit from Setup 3D.
- `...` Settings button (top-right) - Toggle optional stick navigation (OFF by default) or switch back to LVGL.

There is no function menu on an LVGL or Touch UI colour radio. On LVGL, "Save page" is the last row of every
settings page, and the actions that concern the flight controller rather than the
page you are on — reboot, accelerometer calibration, and the VTX table and board
info downloads — are listed on the main menu under "Flight Controller".

<kbd>![Flight controller actions](screenshots/tool_actions.png)</kbd>

#### Saving your changes

Any changes to parameters in the script will not take effect until a save is manually initiated. Change the parameters you want to change, then send them back to the flight controller:

- **Colour radios (LVGL)** - select "Save page", the last row of the page.
- **Colour radios (Touch UI)** - tap **Save** in the bottom bar and confirm.
- **Monochrome radios, OpenTX colour radios, and EdgeTX 2.4.0** - long press [ENTER] to open the function menu, then select "save page".

Leaving a page without saving discards the changes on it.

<kbd>![Function menu](screenshots/tool_menu_bw.png)</kbd>

#### Blackbox

The "Blackbox" page shows whether the flight controller has onboard flash for blackbox logging, and how much of it is used and free. To delete all logs, select "Erase Blackbox Flash" at the end of the page on a colour radio running EdgeTX 2.11.7 / 2.12.1 or newer, or long press [ENTER] and choose "erase flash" from the function menu on other radios. You will be asked to confirm before anything is erased, and erasing can take a while depending on the size of the flash chip. Erasing is not blocked while armed, so disarm first. Logs on an SD card cannot be managed from the script.

#### Setting up VTX tables

If you are using a VTX that supports the SmartAudio or Tramp protocols then bands and channels etc. are managed using VTX tables since Betaflight version 4.1.0. The script will be downloading and storing the current VTX table for every model the first time the model is connected and the script is run. If you change the VTX table, you have to re-load the updated VTX table in the script: on a colour radio running EdgeTX 2.11.7 / 2.12.1 or newer, select "Download VTX Tables" under "Flight Controller" on the main menu; on monochrome radios and other firmware versions, choose the 'vtx tables' option in the function menu.

Depending on the size of the vtx tables and the telemetry protocol used, downloading the vtx tables can take a while.

<kbd>![Download VTX tables](docs/assets/images/download_vtx_tables.gif)</kbd>

Please note that if the "VTX" feature wasn't included in your Betaflight firmware build, the downloading of the VTX tables will be skipped and the VTX menu item won't be available. The initial setup of the VTX/VTX tables must be done using the [Configurator](https://github.com/betaflight/betaflight-configurator).

### Betaflight CMS

**!! IMPORTANT: TBS Crossfire/Tracer only !!**

"Betaflight CMS" lets you access the same CMS menu that is available in the OSD.

<kbd>![Betaflight CMS](docs/assets/images/how_to_use_cms.gif)</kbd>

#### Controls

- [PITCH] - Navigate the current menu.
- [ROLL] - Enter menu or change selected parameter.
- [YAW] - Left to go back and right to enter the "SAVE / EXIT" menu.
- [+] / [ENTER] - Manual refresh. Press if the script doesn't update.
- [EXIT] - Close CMS menu and exit script. **!! IMPORTANT: Single press only. Long press will exit the script without closing CMS and as a result you will not be able to arm !!**

### Magnetic declination

The "Compass" page shows the declination stored in the flight controller and the number of GPS satellites. With 6 satellites or more, use "Calculate from GPS" (on black and white radios, hold [ENTER] and select "calc decl") to calculate the declination for the current position, save it and read it back. The craft must be disarmed.

- The model needs the telemetry sensors `GPS`, `Sats`, `Alt` and `FM`. Use "Discover new" on the telemetry page if they are missing.
- The firmware must be built with magnetometer support, otherwise the page is not shown.
- The date comes from GPS through the flight controller, or from the radio clock if the flight controller does not have it.
- The World Magnetic Model in `SCRIPTS/BF/COMPASS/WMM.COF` is valid for 5 years (WMM-2025: 2025 to 2029). An outdated file still works but gives a warning. To update, replace it with the new `WMM.COF` from [NOAA](https://www.ncei.noaa.gov/products/world-magnetic-model).

### Background script

The optional background script offers RTC synchronization and RSSI through MSP. RSSI will only be sent if no other RSSI source is detected. It can be setup as a special or global function in OpenTX. The image below shows how to run the background script as a special function.

<kbd>![Background script setup](docs/assets/images/background_script_setup.png)</kbd>

## Unstable testing versions

Unstable testing versions of the latest builds of the Lua Script can be downloaded from [here](https://github.com/betaflight/betaflight-tx-lua-scripts-nightlies/releases).

Be aware that these versions are intended for testing / feedback only, and may be buggy or broken. Caution is advised when using these versions.

## Building from source

### Using a Dev Container

- Open this repository in VS Code
- Run `Dev Containers: Reopen in Container`
- The same `.devcontainer` setup is used by GitHub Codespaces, thus you can also click the "Open in GitHub Codespaces" badge above
- The container includes `make`, `lua`/`luac` 5.2, `zip`, `git`, and `bash`
- Run `make` from the root folder

### Building locally

- Be sure to have `make` and Lua 5.2 (`luac`) installed in the path
- For `make release`, you also need `git` and `zip` installed
- Run `make` from the root folder
- The installation files will be created in the `obj` folder. Copy the files to your transmitter as instructed in the '[Installing](#installing)' section as if you unzipped from a downloaded file.

## Disclaimer

The changes in this fork are a hobby project and are not made, reviewed or supported by the Betaflight project.

- You use the scripts at your own risk. They write settings to the flight controller, and a wrong setting can cause loss of control, damage or injury.
- This branch has only been tested in simulation, not on a real radio. Other radios, receivers, flight controllers and firmware versions may behave differently.
- Remove the propellers before you change any settings. Check the saved values, and test carefully before you rely on functions that use the compass, such as GPS Rescue.
- The software comes without any warranty, and the authors are not liable for damages, as described in sections 15 and 16 of the [license](LICENSE).

## License

The scripts are licensed under the [GNU General Public License v3.0](LICENSE), the same license as the original project. If you distribute them, modified or not, you must do so under the same license and make the source code available.

- Original scripts: the Betaflight project and its contributors.
- Magnetic declination, and related changes to the user interface and clock handling: added in this fork, 2025-2027.
- `WMM.COF` is the [World Magnetic Model 2025](https://www.ncei.noaa.gov/metadata/geoportal/rest/metadata/item/gov.noaa.ngdc:WMM2025/html), U.S. Government material that is not subject to copyright protection in the United States and is not covered by the license above. Source: NOAA NCEI Geomagnetic Modeling Team and British Geological Survey, 2024, DOI 10.25921/aqfd-sd83.
- The calculation is tested against [pygeomag](https://github.com/boxpet/pygeomag).
