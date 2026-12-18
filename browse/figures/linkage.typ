// Prior vector geometry with arc markers separated, labels computed in the manuscript math font.
#let linkage(width: 125mm) = {
  let height = width * 244 / 500
  let mark(x, y, size, content) = place(top + left,
    dx: width * x / 500, dy: height * y / 244)[
    #set text(size: width * size / 500)
    #show math.equation: set text(font: "New Computer Modern Math")
    #content
  ]
  // The moving pins in the original SVG are (165,106) and (322,63).
  // Translate both by (-7,-27) to clear the physical link.
  let xy(x,y) = (width*x/500, height*y/244)
  let vec-ink = rgb("#006c60")
  let pen = (paint: vec-ink, thickness: width*2.25/500,cap: "round")
  box(width: width, height: height)[
    #place(top + left)[#image("../assets/linkage_geometry.svg", width: width,
        alt: "Planar linkage with angles measured from the positive ground datum. W points from the crank pin to the rocker pin.")]
    #place(top+left,line(start:xy(158,79),end:xy(315,36),stroke:pen))
    #place(top+left,line(start:xy(302.1,34.9),end:xy(315,36),stroke:pen))
    #place(top+left,line(start:xy(304.4,43.5),end:xy(315,36),stroke:pen))
    #mark(219,24,22,text(fill:vec-ink)[$bold(italic(W))$])
    #mark(102, 115, 22, $a$)
    #mark(244, 92, 22, $b$)
    #mark(319, 124, 22, $c$)
    #mark(213, 197, 22, $d$)
    #mark(63, 215, 22, $O$)
    #mark(359, 215, 22, $G$)
    #mark(140, 151, 22, $theta$)
    #mark(407, 111, 22, $phi.alt$)
    #mark(459, 197, 18, $+x$)
  ]
}
