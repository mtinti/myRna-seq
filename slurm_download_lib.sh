# Download functions for submit_snakemake_slurm_array.sh. Source this file, do not run it.
#
#   fetch_file <url> <md5> <destination>
#       Downloads one file with curl and checks its md5. Returns 0 when the destination
#       holds a file with that md5, and 1 when every attempt failed. It resumes a broken
#       transfer, cuts a stalled one, and deletes a file whose md5 differs.
#   gate_acquire, gate_release
#       The download gate: at most GATE_SLOTS jobs download at the same time, over all
#       nodes. Call gate_acquire before a download and gate_release after it.
#
# The md5 is the only proof of a good file. curl can end without an error on a file
# that is not complete.
#
# Variables, all optional except GATE_DIR:
#   GATE_DIR                 folder on the shared file system that holds the slots
#   GATE_SLOTS               downloads at the same time (default 8)
#   GATE_STALE_SECONDS       a slot that was not renewed for this long belongs to a job
#                            that died, and a waiting job removes it (default 900)
#   GATE_HEARTBEAT_SECONDS   how often the holder renews its slot (default 60)
#   FETCH_TRIES              attempts in one round (default 8)
#   FETCH_WAITS              seconds to wait after each failed round (default
#                            "60 120 240 480 900 1800"). After the last wait and one more
#                            round, fetch_file gives up.

: "${GATE_DIR:?set GATE_DIR to a folder on the shared file system}"
: "${GATE_SLOTS:=8}"
: "${GATE_STALE_SECONDS:=900}"
: "${GATE_HEARTBEAT_SECONDS:=60}"
: "${GATE_OWNER:=${SLURM_JOB_ID:-$$}}"
: "${FETCH_TRIES:=8}"
read -r -a FETCH_WAIT_LIST <<<"${FETCH_WAITS:-60 120 240 480 900 1800}"
GATE_MY_SLOT=""
GATE_HEARTBEAT_PID=""

# A slot is a folder GATE_DIR/slot_<k>. Creating a folder either succeeds or fails as one
# step, so two jobs cannot take the same slot.
gate_acquire() {
    local k slot age
    mkdir -p "$GATE_DIR"
    while true; do
        for k in $(shuf -i 1-"$GATE_SLOTS"); do
            slot=$GATE_DIR/slot_$k
            if mkdir "$slot" 2>/dev/null; then
                echo "$GATE_OWNER" > "$slot/owner"
                GATE_MY_SLOT=$slot
                ( while sleep "$GATE_HEARTBEAT_SECONDS"; do touch "$slot" 2>/dev/null || exit 0; done ) &
                GATE_HEARTBEAT_PID=$!
                return 0
            fi
            age=$(( $(date +%s) - $(stat -c %Y "$slot" 2>/dev/null || date +%s) ))
            if (( age > GATE_STALE_SECONDS )); then
                # The rename succeeds for one waiting job only.
                if mv "$slot" "$slot.stale.$GATE_OWNER" 2>/dev/null; then
                    echo "gate: removed the stale slot $slot (owner $(cat "$slot.stale.$GATE_OWNER/owner" 2>/dev/null), $age s old)" >&2
                    rm -rf -- "$GATE_DIR/slot_$k.stale.$GATE_OWNER"
                fi
            fi
        done
        sleep $(( 15 + RANDOM % 20 ))
    done
}

gate_release() {
    if [[ -n "$GATE_HEARTBEAT_PID" ]]; then
        kill "$GATE_HEARTBEAT_PID" 2>/dev/null || true
        wait "$GATE_HEARTBEAT_PID" 2>/dev/null || true
        GATE_HEARTBEAT_PID=""
    fi
    # Remove the slot only when this job still owns it.
    if [[ -n "$GATE_MY_SLOT" && "$GATE_MY_SLOT" == "$GATE_DIR"/slot_* && -d "$GATE_MY_SLOT" ]]; then
        if [[ "$(cat "$GATE_MY_SLOT/owner" 2>/dev/null)" == "$GATE_OWNER" ]]; then
            rm -f -- "$GATE_MY_SLOT/owner"
            rmdir -- "$GATE_MY_SLOT" 2>/dev/null || true
        fi
    fi
    GATE_MY_SLOT=""
}

fetch_file() { # <url> <md5> <destination>
    local url=$1 want=$2 dest=$3
    local part=$dest.part round=0 try before after result rc code complete got started=$SECONDS
    if [[ -s "$dest" && "$(md5sum "$dest" | cut -d' ' -f1)" == "$want" ]]; then
        echo "fetch $(basename "$dest"): present with the expected md5"
        return 0
    fi
    while true; do
        complete=no
        for (( try = 1; try <= FETCH_TRIES; try++ )); do
            before=$(stat -c %s "$part" 2>/dev/null || echo 0)
            # --speed-limit and --speed-time cut a transfer that stays under 20 kB/s for
            # 3 minutes. "-C -" resumes a partial file.
            result=$(curl -sS -f -L --connect-timeout 30 --speed-limit 20000 --speed-time 180 -C - \
                          -o "$part" -w '%{http_code} %{size_download} %{speed_download} %{time_total}' \
                          "$url" 2>"$part.err") && rc=0 || rc=$?
            after=$(stat -c %s "$part" 2>/dev/null || echo 0)
            code=${result%% *}
            echo "fetch $(basename "$dest") curl_exit=$rc http=$code bytes_before=$before bytes_after=$after" \
                 "transfer=[$result] $(head -c 150 "$part.err" 2>/dev/null | tr '\n' ' ')"
            # HTTP 416 answers a resume request for a file that is complete already.
            if (( rc == 0 )) || [[ "$code" == 416 ]]; then
                complete=yes
                break
            fi
            if [[ "$code" == 404 ]]; then
                echo "fetch $(basename "$dest"): the server answers that the file does not exist (HTTP 404). Check the link."
                rm -f "$part" "$part.err"
                return 1
            fi
            # A transfer that made progress starts the waits again.
            (( after > before + 1048576 )) && round=0
            sleep 5
        done
        if [[ "$complete" == yes ]]; then
            got=$(md5sum "$part" | cut -d' ' -f1)
            if [[ "$got" == "$want" ]]; then
                mv "$part" "$dest"
                rm -f "$part.err"
                echo "fetch $(basename "$dest"): md5 matched, $(stat -c %s "$dest") bytes, $(( SECONDS - started )) s"
                return 0
            fi
            echo "fetch $(basename "$dest"): md5 is $got, expected $want. Deleting the file and starting again."
            rm -f "$part"
        fi
        if (( round >= ${#FETCH_WAIT_LIST[@]} )); then
            echo "fetch $(basename "$dest"): giving up after $(( SECONDS - started )) s"
            rm -f "$part" "$part.err"
            return 1
        fi
        echo "fetch $(basename "$dest"): waiting ${FETCH_WAIT_LIST[$round]} s before the next round"
        sleep "${FETCH_WAIT_LIST[$round]}"
        round=$(( round + 1 ))
    done
}
