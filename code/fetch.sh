#!/bin/sh
# usage: fetch.sh keylist destdir [parallel]  -- downloads keys from stpubdata (skips existing)
dest="$2"; P="${3:-6}"
xargs -P "$P" -I{} sh -c 'f="'"$dest"'/$(basename "{}")"; [ -s "$f" ] || curl -s -f --retry 5 --retry-delay 2 -m 900 -o "$f.part" "https://stpubdata.s3.amazonaws.com/{}" && mv "$f.part" "$f" 2>/dev/null' < "$1"
