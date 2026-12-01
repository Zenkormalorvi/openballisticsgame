# Beacon Ridge

Beacon Ridge is a 640×480 mountain relay game for Linux and the RG35XX Pro. Use a fictional pulse rifle to bring three remote beacons online at each of five mountain stations. The landscape fills the field view, with a visible rifle at 1× and a magnified optical display at 2× and 4×.

![Mirror Inlet at 1× with the pulse rifle and receiver display](field-view.png)

## First relay

1. Enter Mirror Inlet and read the call sign in the upper-right corner.
2. Open the **scope chart** with **C** on PC or **L1** on the handheld. Find the row for the call sign. Use up/down to select the prism or waveform dial, then left/right to match both values. Return with **Space** or **A**.
3. Aim at the light-coloured disc and send a pulse. A matching contact lights the beacon and activates the next one at a different position. Repeat until the station reports **Station online**, then open setup and choose the next station.
4. Try a traversing plate, mist, or the smaller summit targets. The plate keeps moving during the pulse delay. **Tab** or **Y** opens the shot notebook with the impact plot, code and receiver response.

The chart controls the pulse colour and waveform used by the receiver. Chart and notebook views pause the instrument. Links persist across station changes during a session. After all three links at a station, the final plate stays available for practice.

## Play on a Linux PC

For a 64-bit Intel or AMD PC, download [Beacon-Ridge-x86_64.AppImage](https://raw.githubusercontent.com/Zenkormalorvi/openballisticsgame/game-prototype/game/dist/Beacon-Ridge-x86_64.AppImage). From the folder containing the download, run the following commands.

```sh
chmod +x Beacon-Ridge-x86_64.AppImage
./Beacon-Ridge-x86_64.AppImage
```

If your system reports that FUSE is unavailable, use `./Beacon-Ridge-x86_64.AppImage --appimage-extract-and-run`.

For ARM Linux or a PC with LÖVE 11.5 already installed, download [Beacon-Ridge.love](https://raw.githubusercontent.com/Zenkormalorvi/openballisticsgame/game-prototype/game/dist/Beacon-Ridge.love) and run `love Beacon-Ridge.love`.

Press **Space** at setup to enter the range. Aim with the arrow keys, press **Space** to send a pulse, and press **Tab** to inspect the return in your notebook.

## Install on muOS

1. Open PortMaster on the handheld and update it so its bundled LÖVE 11.5 runtime is available.
2. Download [Beacon-Ridge-muOS.zip](dist/Beacon-Ridge-muOS.zip) using GitHub's **Download raw file** button. Extract the contents onto the SD card in the same Ports content folder that contains your other playable port launchers (commonly `ROMS/Ports/`).
3. Keep `Beacon Ridge.sh` and the entire `beaconridge/` folder side by side. Launch **Explore Content → Ports → Beacon Ridge**. If muOS asks for a core, select the same Ports script launcher used by your other PortMaster games.
4. If the game returns immediately to the menu, read `beaconridge/launch.log` on the card. Saves live in `beaconridge/save/`.

## Controls

| Action | RG35XX Pro | Desktop keyboard |
| --- | --- | --- |
| Set up the station | D-pad up/down to select, left/right to change | Arrow keys |
| Open instrument or send pulse | A | Space |
| Pan instrument | D-pad or left stick | Arrows or WASD |
| Fine pan | Hold B | Hold Shift |
| Open scope chart / return | L1 | C |
| Toggle fullscreen | Automatic | F11 |
| Cycle magnification | X | Z |
| Open or close notebook | Y | Tab |
| Browse readings | D-pad left/right | Left/right arrows |
| Pause and open setup / resume | Start | Enter |
| Quit from setup | Select | Esc |

The notebook holds the last 60 readings from this session. Each completed reading also appends to `relay-observations.csv` in the LÖVE save directory (under `beaconridge/save/` on muOS). The CSV includes time, station, target motion, visibility, optic setting, air readings and the sample position in plate radii, with positive axes pointing right and down. It also records the call sign, prism, waveform and receiver response. Setup and notebook views pause the simulation.

## Develop

From the repository root, run `love game/src` with LÖVE 11.5 installed. Run `python3 game/package.py` to regenerate the handheld ZIP and desktop `.love` bundle. On x86-64 Linux, run `game/package-linux.sh /path/to/love-11.5-x86_64.AppImage` with `appimagetool` on your PATH to build the standalone Linux download in `game/dist/`. Use the official executable LÖVE 11.5 AppImage as the runtime.

Station temperature and pressure use the first layer of the U.S. Standard Atmosphere, with the constants and pressure equation in [OpenBallistics atmosphere.rs](../crates/openballistics/src/atmosphere.rs) and the Celsius offset in [units.rs](../crates/openballistics/src/units.rs). See [atmosphere.lua](src/atmosphere.lua). Elevations are geopotential metres. The displayed weather values represent standard air at each station. Mist is a selectable optical condition. Temperature also drives sky tint and snow coverage.

The fictional pulse timing and plate motion live in [course.lua](src/course.lua). The handheld runs the Lua instrument directly through PortMaster’s LÖVE runtime.
