#!/bin/sh
# Rebuild the one-file article with cached TeX resources. No network access.
set -eu
umask 077
test "$#" = 1 || { echo 'Usage: sh build.sh NEW_DIRECTORY' >&2; exit 2; }
here=$(CDPATH='' cd -- "$(dirname "$0")" && pwd)
export SOURCE_DATE_EPOCH=1797604720 FORCE_SOURCE_DATE=1
: "${TECTONIC_CACHE_DIR:?Point to a populated private copy of the TeX cache}"
mkdir "$1"
cp "$here/manuscript.tex" "$1/"
cd "$1"
export TMPDIR="$PWD" TEMP="$PWD" TMP="$PWD" XDG_CACHE_HOME="$PWD/cache"
tectonic --untrusted --only-cached --keep-logs --keep-intermediates manuscript.tex >render.log 2>&1 || { cat render.log; exit 1; }
pdftotext -layout manuscript.pdf layout.txt
pdftotext -bbox manuscript.pdf bbox.html
pdfinfo manuscript.pdf >info.txt
pdfinfo -url manuscript.pdf >urls.txt
pdfinfo -dests manuscript.pdf >destinations.txt
pdffonts manuscript.pdf >fonts.txt
shasum -a 256 manuscript.tex manuscript.pdf
grep -E 'Pages:|Page size:' info.txt
grep -iE 'Overfull|Underfull|Missing character|undefined|warning:|error:' render.log | head -24 || true
