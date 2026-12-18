// Proof schematic for Proposition 1. All geometry is editable vector primitives.
// Units below are mm at the intended 157-mm manuscript placement. No data layer.
#let cube-points = (
  (0,0,0), (1,0,0), (0,1,0), (1,1,0),
  (0,0,1), (1,0,1), (0,1,1), (1,1,1),
)
#let cube-edges = {
  let e = ()
  for v in cube-points {
    let (d,a,c) = v
    if d == 0 { e.push((v,(1,a,c))) }
    if a == 0 { e.push((v,(d,1,c))) }
    if c == 0 { e.push((v,(d,a,1))) }
  }
  e
}
#let schematic-width = 157mm
#let schematic-height = 76mm
#let fixed-root-example = (
  start: (24, 64), boundary: (37, 51),
  left: 8, right: 43, top: 51, bottom: 71,
)
#let projection-example = (
  left: (15,56), foot: (34,56), right: (55,56), origin: (34,70),
)
#let spatial-figure(width: schematic-width) = {
  let sc = width / schematic-width
  let mmxy(p) = (p.at(0) * sc * 1mm, p.at(1) * sc * 1mm)
  let lift(offset, p) = (p.at(0) + offset, p.at(1))
  let ink = rgb("#222222")
  let mid = rgb("#515151")
  let scaffold = rgb("#777777")
  let div = rgb("#c1c1c1")
  let bright = white
  let solid = (paint: ink, thickness: .82pt*sc, cap: "round")
  let thin = (paint: mid, thickness: .57pt*sc, cap: "round")
  let dashed = (paint: scaffold, thickness: .53pt*sc, dash: "dashed")
  let guide = (paint: div, thickness: .43pt*sc)
  let wire(p, q, pen) = place(top + left, line(start: mmxy(p), end: mmxy(q), stroke: pen))
  let mark(x, y, value, size: 9.5pt, weight: "regular") = {
    place(top + left, dx: x*sc*1mm, dy: y*sc*1mm)[
      #set text(font: "Libertinus Serif", fill: ink, size: size*sc, weight: weight)
      #show math.equation: set text(font: "New Computer Modern Math")
      #value
    ]
  }
  let disk(p, rad: .78, fill: ink, pen: none) = {
    let (px,py)=p
    place(top + left, dx: (px - rad)*sc*1mm, dy: (py - rad)*sc*1mm,
      circle(radius: rad*sc*1mm, fill: fill, stroke: pen))
  }
  let arrow(p,q,pen,head: 1.72,half: .83) = {
    let (x0,y0)=p
    let (x,y)=q
    let dx=x - x0
    let dy=y - y0
    let n=calc.sqrt(dx*dx+dy*dy)
    let ux=dx/n
    let uy=dy/n
    let c=(x - head*ux,y - head*uy)
    wire(p,q,pen)
    wire((c.at(0) - half*uy,c.at(1)+half*ux),q,pen)
    wire((c.at(0)+half*uy,c.at(1) - half*ux),q,pen)
  }
  let cube(offset, retain-edges) = {
    assert(cube-points.len() == 8 and cube-edges.len() == 12)
    let pos(p) = {
      let (d,a,c)=p
      (offset+24+25*d+13*c, 31 - 13*a - 7*c)
    }
    // The front and back faces encode c- and c+. At least d,c vary.
    let forbidden = if retain-edges { 1 } else { 0 }
    let keep(p) = p.at(0) != forbidden or p.at(2) != forbidden
    let selected(edge) = retain-edges and keep(edge.at(0)) and keep(edge.at(1))
    assert(cube-points.filter(keep).len() == 6)
    assert(cube-edges.filter(selected).len() == (if retain-edges { 7 } else { 0 }))
    for active in (false,true) {
      for edge in cube-edges {
        if selected(edge) == active {
          let (a,b) = edge
          wire(pos(a),pos(b),if active { solid } else { dashed })
        }
      }
    }
    for p in cube-points {
      let (x,y) = pos(p)
      if keep(p) {
        disk((x,y),rad:.91)
      } else {
        disk((x,y),rad:1.17,fill:bright,pen:thin)
        wire((x - .77,y - .77),(x + .77,y + .77),thin)
        wire((x - .77,y + .77),(x + .77,y - .77),thin)
      }
    }
    let o=(offset+7,30.5)
    arrow(o,(offset+15.2,30.5),thin,head:1.2,half:.6)
    arrow(o,(offset+7,22.6),thin,head:1.2,half:.6)
    arrow(o,(offset+13,27.27),thin,head:1.2,half:.6)
    mark(offset+15.9,28.6,$d$)
    mark(offset+4.6,18.8,$a$)
    mark(offset+13.9,22.4,$c$)
  }
  box(width: width,height: schematic-height*sc,fill: bright)[
    #wire((78.5,2.0),(78.5,74.3),guide)
    #wire((2,40),(155,40),guide)
    #mark(3,1.8,[(a) Upper-angle search at $b=b_(-)$],size:10.0pt,weight:"bold")
    #mark(82,1.8,[(b) Lower-angle search at $b=b_(+)$],size:10.0pt,weight:"bold")
    #cube(0,false)
    #cube(79,true)
    #mark(27,34.2,[6 candidate vertices],size:9.35pt)
    #mark(100,34.2,[6 vertices and 7 candidate edges],size:9.35pt)
    #mark(3,42.2,[(c) Slide at the actual minimum],size:10.0pt,weight:"bold")
    #mark(82,42.2,[(d) Project at the lower trial $psi$],size:10.0pt,weight:"bold")
    #{
      let k=fixed-root-example
      assert(k.boundary.at(1)==k.top and k.boundary.at(0) < k.right and
             k.boundary.at(0) - k.start.at(0)==k.start.at(1) - k.boundary.at(1))
      wire((k.left,k.top),(k.right,k.top),solid)
      wire((k.right,k.top),(k.right,k.bottom),thin)
      arrow((k.left,k.bottom),(k.left,48.5),thin,head:1.5,half:.75)
      arrow((k.left,k.bottom),(45.5,k.bottom),thin,head:1.5,half:.75)
      arrow(k.start,k.boundary,solid,head:2.08,half:.91)
      disk(k.start)
      disk(k.boundary,rad:.84)
      mark(3.6,48.4,$a$)
      mark(46.6,68.4,$d$)
      mark(15.8,61.5,$q_*$)
      mark(39.0,47.2,$q_1$)
      mark(51.2,51.25,[$theta=0$, $c$ fixed],size:9.0pt)
      mark(51.2,57.2,[$d-a$ constant],size:9.0pt)
      mark(51.2,63.1,[$bold(italic(W))$, $phi.alt_(*)$ fixed],size:9.0pt)
    }
    #{
      let shift=79
      let m=projection-example
      let l=lift(shift,m.left)
      let f=lift(shift,m.foot)
      let h=lift(shift,m.right)
      let o=lift(shift,m.origin)
      assert(l.at(0) < f.at(0) and f.at(0) < h.at(0))
      assert(l.at(1)==f.at(1) and f.at(1)==h.at(1) and o.at(0)==f.at(0))
      arrow(lift(shift,(9,70)),lift(shift,(58,70)),thin,head:1.4,half:.72)
      wire(o,f,dashed)
      wire(l,h,solid)
      let rt0=lift(shift,(34,58.8))
      let rt1=lift(shift,(36.8,58.8))
      let rt2=lift(shift,(36.8,56))
      wire(rt0,rt1,thin)
      wire(rt1,rt2,thin)
      disk(l,rad:.83,fill:bright,pen:solid)
      disk(h,rad:.83,fill:bright,pen:solid)
      disk(f,rad:.78)
      arrow(lift(shift,(56.5,56)),lift(shift,(64,56)),thin,head:1.4,half:.72)
      mark(shift+10.2,50.15,$x=l$)
      mark(shift+27.8,50.15,$x=x_*$)
      mark(shift+50.3,50.15,$x=h$)
      mark(shift+65.8,53.5,$bold(italic(v))$)
      mark(shift+36.7,61.2,$bold(italic(W))(x_*)$,size:9.1pt)
      mark(shift+31.5,70.65,$0$,size:9.1pt)
      mark(shift+58.8,68.2,$bold(italic(W)) dot.op bold(italic(v))$,size:8.7pt)
    }
  ]
}


