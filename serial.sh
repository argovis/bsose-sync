#!/usr/bin/env bash
set -euo pipefail

# Load one bgose variable into mongodb, one (time chunk, latitude chunk) at a time.
#
# usage: bash serial.sh
#
# Safe to re-run after a crash or power cycle: finished chunks are recorded in
# $PROGRESS and skipped next time; the chunk that was interrupted is simply run
# again from its start, which overwrites what it had already written with the same values.
#
# Time chunks must be loaded oldest first for any given grid point; the loop order below does that.
# Don't run two copies of this script for the same variable at once.

# ---- settings: edit these ---------------------------------------------------
DATADIR=/data/SOSE/SOSE/BGOSE6/ITER042/MONTHLY                      # directory on this host holding the upstream netcdf file
FILE=Theta_bgoseI042_2013to2025_monthly.nc
VARIABLE=THETA
UNITS="degC"                                        # upstream file has no units / long_name attributes, so set them here
LONG_NAME="Potential Temperature"
IMAGE=argovis/bsose-sync:bgose
NETWORK=bgose
MONGODB_URI=mongodb://bgose_database/argo
TIME_CHUNK=12                                       # timesteps per chunk; 12 = one year of monthly data
LAT_CHUNK=10                                        # latitude rows per chunk
NLON=2160
PROGRESS=progress_${VARIABLE}.txt                   # one line per finished chunk
# -----------------------------------------------------------------------------

if [ ! -f "$DATADIR/$FILE" ]; then
    echo "can't find $DATADIR/$FILE; set DATADIR and FILE at the top of this script"
    exit 1
fi

# discover the grid size from the upstream file header, lines like "	YC = 1566 ;"
header=$(docker container run --rm -v "$DATADIR":/tmp "$IMAGE" ncdump -h "/tmp/$FILE")
NLAT=$(echo "$header" | awk '$1=="YC" && $2=="=" {print $3; exit}')
NTIME=$(echo "$header" | awk '$1=="time" && $2=="=" {print $3; exit}')
if ! [[ "$NLAT" =~ ^[0-9]+$ && "$NTIME" =~ ^[0-9]+$ ]]; then
    echo "couldn't read YC and time dimension sizes from the header of $FILE (got YC='$NLAT', time='$NTIME')"
    exit 1
fi
echo "$FILE: $NLAT latitudes, $NTIME timesteps"

touch "$PROGRESS"

for (( tlo=0; tlo<NTIME; tlo+=TIME_CHUNK )); do
    thi=$(( tlo + TIME_CHUNK ))
    if [ "$thi" -gt "$NTIME" ]; then
        thi=$NTIME
    fi

    for (( ylo=0; ylo<NLAT; ylo+=LAT_CHUNK )); do
        yhi=$(( ylo + LAT_CHUNK ))
        if [ "$yhi" -gt "$NLAT" ]; then
            yhi=$NLAT
        fi

        chunk="$VARIABLE time $tlo $thi lat $ylo $yhi"

        if grep -qxF "$chunk" "$PROGRESS"; then
            echo "skipping finished chunk: $chunk"
            continue
        fi

        echo "$(date -u +%FT%TZ) starting chunk: $chunk"
        until docker container run --rm --network "$NETWORK" --env MONGODB_URI="$MONGODB_URI" -v "$DATADIR":/tmp "$IMAGE" \
            target/release/bsose-sync "/tmp/$FILE" "$VARIABLE" "$ylo" "$yhi" 0 "$NLON" "$tlo" "$thi" "$UNITS" "$LONG_NAME"; do
            echo "❌ $(date -u +%FT%TZ) failed chunk: $chunk — retrying in 300s..."
            sleep 300
        done

        echo "$chunk" >> "$PROGRESS"
        echo "✅ $(date -u +%FT%TZ) finished chunk: $chunk"
    done
done

echo "all chunks finished for $VARIABLE"
