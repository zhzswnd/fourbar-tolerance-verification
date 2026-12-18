# Figure 1 | Kinematic notation

`assets/linkage.svg` is the original R4 source (SHA-256 aeae08fe1a5ffa25c65643d2da663e0b01b53e4caff39050e30b2f44591dae08). The build removes the original text group, then splits the same two arc commands into separate paths. This gives each counterclockwise positive angle its own end marker even when an SVG renderer treats the combined path as one arrow. No point, radius, length, direction or joint changed. The regenerated geometry is `assets/linkage_geometry.svg` (SHA-256 e58034517a911d545eb9193df036dd23d4214b7e22bb3ee493db0cbebf91f906). The native label for the frame length d moves from coordinate y=192 to y=197 to clear the link. The ten editable math labels are in `linkage.typ`.

The mechanism is schematic, not to scale. Typst 0.15.1 renders it at 104 mm in the paper and 125 mm as a standalone vector PDF. OpenAI tools assisted with the marker and label changes. No image generator or measured trace was used. The R8 coupler vector W is translated parallel to the moving link by (-7,-27) in source units and points from the crank pin toward the rocker pin.


