# East-Bay-Trout-Map
## Wall map

`output/east_bay_trout_24x36.pdf` / `.jpg`: 24 x 36 in, 300 dpi, UTM 10N, 1:157,500.

Rebuild: run `scripts/00_dem.py` to `06_context.py` in order (public source data goes in `data/raw`, caches in `data/proc`; neither is committed), then `DPI=300 python scripts/07_map.py`. Lower `DPI` writes a preview to `data/proc/preview.png`. Label checks (`map_qa.py`) run on every render.

`data/trout_reaches.geojson` holds the trout reaches with status, length and the evidence for each.
