# Beacon Ridge

A LÖVE 11.5 arcade target course for the Anbernic RG35XX Pro running muOS with PortMaster. Shoot pulses at signal discs across five mountain stations. A pulse lands where you fired it after a short delay. The discs keep moving during flight. Each station gives you three pulses. The outer, middle and centre rings score 30, 60 and 100 points. A perfect run is 1,500 points. Your course best saves locally.

## Install on muOS

1. Open PortMaster on the handheld and update it so its bundled LÖVE 11.5 runtime is available.
2. Download [Beacon-Ridge-muOS.zip](dist/Beacon-Ridge-muOS.zip) using GitHub's **Download raw file** button. Extract the contents onto the SD card in the same Ports content folder that contains your other playable port launchers (commonly `ROMS/Ports/`).
3. Keep `Beacon Ridge.sh` and the entire `beaconridge/` folder side by side. Launch **Explore Content → Ports → Beacon Ridge**. If muOS asks for a core, select the same Ports script launcher used by your other PortMaster games.
4. If the game returns immediately to the menu, read `beaconridge/launch.log` on the card. Saves live in `beaconridge/save/`.

| Action | RG35XX Pro | Desktop keyboard |
| --- | --- | --- |
| Aim | D-pad or left stick | Arrows or WASD |
| Fine aim | Hold B while aiming | Hold Shift while aiming |
| Start, fire or play again | A | Space |
| Pause or resume | Start | Enter |
| Quit | Select while paused or at title/results | Esc while paused or at title/results |

## Develop

From the repository root, run `love game/src` with LÖVE 11.5 installed. Run `python3 game/package.py` to regenerate the handheld ZIP. The inner `.love` file also runs on desktop LÖVE 11.5.

The course uses temperature at each station's geopotential elevation to set the sky tint and mountain snow coverage. The temperature comes from the first layer of the U.S. Standard Atmosphere using the base temperature and lapse rate in [OpenBallistics atmosphere.rs](../crates/openballistics/src/atmosphere.rs) and the Celsius offset in [units.rs](../crates/openballistics/src/units.rs). See [atmosphere.lua](src/atmosphere.lua) for the calculation. The pulse and moving-disc rules use screen coordinates, course tiles and arcade timing in [course.lua](src/course.lua). The handheld runs the Lua game directly through PortMaster's LÖVE runtime.
