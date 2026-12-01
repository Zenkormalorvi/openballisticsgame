# Beacon Ridge

A handheld range simulator for LÖVE 11.5 on the RG35XX Pro. Set up at one of five mountain stations, choose a fixed or traversing plate, and inspect it at 1x, 2x or 4x. Clear and mist conditions change visibility. Take as many observations as you like and switch stations when ready.

Aim the instrument, send a pulse and wait for the receiver. Each pulse samples the scene at the position chosen on release after a station-specific delay. A traversing plate keeps moving during that interval. The notebook shows each return relative to the plate centre at the instant of sampling. Orange marks the selected reading. Smaller marks show recent readings with matching station, motion and visibility settings. A ring around a mark at the edge indicates a return outside the plotted area.

## Install on muOS

1. Open PortMaster on the handheld and update it so its bundled LÖVE 11.5 runtime is available.
2. Download [Beacon-Ridge-muOS.zip](dist/Beacon-Ridge-muOS.zip) using GitHub's **Download raw file** button. Extract the contents onto the SD card in the same Ports content folder that contains your other playable port launchers (commonly `ROMS/Ports/`).
3. Keep `Beacon Ridge.sh` and the entire `beaconridge/` folder side by side. Launch **Explore Content → Ports → Beacon Ridge**. If muOS asks for a core, select the same Ports script launcher used by your other PortMaster games.
4. If the game returns immediately to the menu, read `beaconridge/launch.log` on the card. Saves live in `beaconridge/save/`.

| Action | RG35XX Pro | Desktop keyboard |
| --- | --- | --- |
| Set up the station | D-pad up/down to select, left/right to change | Arrow keys |
| Open instrument or send pulse | A | Space |
| Pan instrument | D-pad or left stick | Arrows or WASD |
| Fine pan | Hold B | Hold Shift |
| Cycle magnification | X | Z |
| Open or close notebook | Y | Tab |
| Browse readings | D-pad left/right | Left/right arrows |
| Pause and open setup / resume | Start | Enter |
| Quit from setup | Select | Esc |

The notebook holds the last 60 readings from this session. Each completed reading also appends to `observations.csv` in the LÖVE save directory (under `beaconridge/save/` on muOS). The CSV includes time, station, target motion, visibility, optic setting, air readings and the sample position in plate radii, with positive axes pointing right and down. Setup and notebook views pause the simulation.

## Develop

From the repository root, run `love game/src` with LÖVE 11.5 installed. Run `python3 game/package.py` to regenerate the handheld ZIP. The inner `.love` file also runs on desktop LÖVE 11.5.

Station temperature and pressure use the first layer of the U.S. Standard Atmosphere, with the constants and pressure equation in [OpenBallistics atmosphere.rs](../crates/openballistics/src/atmosphere.rs) and the Celsius offset in [units.rs](../crates/openballistics/src/units.rs). See [atmosphere.lua](src/atmosphere.lua). Elevations are geopotential metres. The displayed weather values represent standard air at each station. Mist is a selectable optical condition. Temperature also drives sky tint and snow coverage.

The fictional pulse timing and plate motion live in [course.lua](src/course.lua). The handheld runs the Lua instrument directly through PortMaster’s LÖVE runtime.
