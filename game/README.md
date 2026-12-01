# Beacon Ridge

A short F-Class-style club match for LÖVE 11.5, Linux PCs and the RG35XX Pro. Pick a venue and shoot one fixed paper target for the whole card. The first two shots are practice. The following ten count toward a maximum of 100. The centre X scores ten and is counted separately. These are simplified game scoring rings.

![Match on the range](field-view.png)

Use the scoring monitor at any time to see the shot plot and card. Practice marks are hollow, record marks are solid, and the selected mark has a white outline. Returns outside the diagram appear at its edge. M means a miss. After the tenth record shot, the final card stays on screen until you start a new match or exit.

## Play on a Linux PC

For a 64-bit Intel or AMD PC, download [Beacon-Ridge-x86_64.AppImage](https://raw.githubusercontent.com/Zenkormalorvi/openballisticsgame/game-prototype/game/dist/Beacon-Ridge-x86_64.AppImage). From the folder containing the download, run the following commands.

```sh
chmod +x Beacon-Ridge-x86_64.AppImage
./Beacon-Ridge-x86_64.AppImage
```

If your system reports that FUSE is unavailable, use `./Beacon-Ridge-x86_64.AppImage --appimage-extract-and-run`.

For ARM Linux or a PC with LÖVE 11.5 already installed, download [Beacon-Ridge.love](https://raw.githubusercontent.com/Zenkormalorvi/openballisticsgame/game-prototype/game/dist/Beacon-Ridge.love) and run `love Beacon-Ridge.love`.

## Install on muOS

1. Open PortMaster on the handheld and update it so its bundled LÖVE 11.5 runtime is available.
2. Download [Beacon-Ridge-muOS.zip](dist/Beacon-Ridge-muOS.zip) using GitHub's **Download raw file** button. Extract the contents onto the SD card in the same Ports content folder that contains your other playable port launchers (commonly `ROMS/Ports/`).
3. Keep `Beacon Ridge.sh` and the entire `beaconridge/` folder side by side. Launch **Explore Content → Ports → Beacon Ridge**. If muOS asks for a core, select the same Ports script launcher used by your other PortMaster games.
4. If the game returns immediately to the menu, read `beaconridge/launch.log` on the card. Saves live in `beaconridge/save/`.

## Controls

| Action | RG35XX Pro | Desktop keyboard |
| --- | --- | --- |
| Choose venue before match | D-pad left/right | Left/right arrows |
| Start match or fire | A | Space |
| Aim | D-pad or left stick | Arrows or WASD |
| Fine movement | Hold B | Hold Shift |
| Cycle field view and scope | X | Z |
| Open or close scoring monitor | Y | Tab |
| Review shot on monitor | D-pad left/right | Left/right arrows |
| Pause or resume | Start | Enter |
| New match from final card | Start | Enter |
| Quit from briefing, pause or final card | Select | Esc |
| Toggle fullscreen | Automatic | F11 |

Shots are also appended to `match-shots.csv` in the LÖVE save directory. Each row includes the phase, mark and cumulative record score. On muOS the save directory is under `beaconridge/save/`.

## Develop

From the repository root, run `love game/src`. Run `python3 game/package.py` to build the .love file and muOS ZIP. On x86-64 Linux, run `game/package-linux.sh /path/to/love-11.5-x86_64.AppImage` with `appimagetool` on your PATH to build the standalone desktop download.

The landscape and briefing use the first-layer temperature and pressure from [OpenBallistics atmosphere.rs](../crates/openballistics/src/atmosphere.rs). Match scoring uses the illustrated target and game cursor in [course.lua](src/course.lua).
