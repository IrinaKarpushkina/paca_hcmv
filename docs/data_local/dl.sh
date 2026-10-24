#!/usr/bin/env bash
# resumable downloader: run repeatedly until it prints ALL_DONE
end=$((SECONDS+160))
while read u; do f=$(basename "$u"); [ -s "$f" ] && continue
  left=$((end-SECONDS)); [ $left -lt 10 ] && { echo "TIME_UP"; exit 0; }
  if curl -sS -f -C - --max-time $left -o "$f.part" "$u"; then mv "$f.part" "$f"; echo "done $f"; else echo "partial $f $(stat -c %s $f.part 2>/dev/null)"; exit 0; fi
done < urls.txt
echo ALL_DONE
