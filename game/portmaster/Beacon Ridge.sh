#!/bin/bash
# muOS runs launchers from the Ports content folder. Keep the game beside it.
port_dir="$(cd -- "$(dirname -- "$0")" && pwd -P)" || exit 1
game_dir="$port_dir/beaconridge"
cd "$game_dir" || exit 1
exec > "$game_dir/launch.log" 2>&1

for candidate in /mnt/mmc/MUOS/PortMaster /opt/system/Tools/PortMaster /opt/tools/PortMaster "${XDG_DATA_HOME:-$HOME/.local/share}/PortMaster" /roms/ports/PortMaster; do
    if [[ -f "$candidate/control.txt" ]]; then
        controlfolder="$candidate"
        break
    fi
done
if [[ ! -f "${controlfolder:-}/control.txt" ]]; then
    echo "Open PortMaster once on the handheld, then launch Beacon Ridge again."
    exit 1
fi
source "$controlfolder/control.txt"
if [[ -f "$controlfolder/mod_${CFW_NAME}.txt" ]]; then
    source "$controlfolder/mod_${CFW_NAME}.txt"
fi
get_controls
runtime="$controlfolder/runtimes/love_11.5/love.txt"
if [[ ! -r "$runtime" ]]; then
    echo "Update PortMaster to a version with the LÖVE 11.5 runtime."
    exit 1
fi
source "$runtime"
[[ -x "$LOVE_BINARY" ]] || { echo "LÖVE runtime missing for $DEVICE_ARCH"; exit 1; }

export BEACON_HANDHELD=1
export XDG_DATA_HOME="$game_dir/save"
mkdir -p "$XDG_DATA_HOME" || exit 1
cd "$game_dir" || exit 1
# PortMaster supplies command prefixes (including arguments) for both helpers.
$GPTOKEYB "$LOVE_GPTK" -c "$game_dir/controls.gptk" &
mapper_pid=$!
trap 'kill "$mapper_pid" 2>/dev/null; pm_finish' EXIT
pm_platform_helper "$LOVE_BINARY"
$LOVE_RUN "$game_dir/beaconridge.love"
