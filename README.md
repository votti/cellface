# Cellface

A Pebble Round 2 (gabbro) watchface: human fibroblasts, drawn as in a brightfield
microscope, crawl into the digits of a 24-hour clock every minute.

- Every hour a rounded cell in the colon divides.
- Cells divide about once a day, so the culture doubles daily until it is confluent (80 cells).
- Tap to shuffle the cells; double-tap to passage the culture back to 34 cells.
- Settings (phone): optional stains for nuclei, cell body and mitochondria, each with its own colour.

## Build and run

```sh
uv tool install pebble-tool --python 3.13
pebble sdk install latest
pebble build
pebble install --emulator gabbro
pebble emu-set-time --emulator gabbro 08:22:00
pebble emu-tap --emulator gabbro
pebble emu-app-config --emulator gabbro
pebble kill
```

The emulator needs `libsdl2-2.0-0`. Run one emulator at a time.

## Layout

- `src/c/main.c`: watchface (cell model, migration, division, drawing)
- `src/pkjs/`: Clay settings page
- `mockups/index.html`: interactive browser mockup used for the design
- `store/`: appstore screenshots, banner and listing text
