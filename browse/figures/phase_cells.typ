// Proposition 2 and Section S1, an exact mathematical illustration, not data.
// All dimensions in millimetres. Increasing t traverses both semicircles CCW.
#let phase-width = 157mm
#let phase-height = 63mm
#let checks = (-1, -0.5, 0, 0.25, 0.5, 0.75, 1)
#let sgn(x) = if x < 0 {-1} else if x==0 {0} else {1}
#let psign(t) = sgn(t * (2*t - 1) * (2*t - 1))
#let qsign(t) = sgn(2*t - 1)
#let signs = checks.map(t => (psign(t), qsign(t)))
#let phase-cells() = {
  let ink = rgb("#191919")
  let gray = rgb("#555555")
  let pale = rgb("#b5b5b5")
  let pt2(p) = (p.at(0)*1mm, p.at(1)*1mm)
  let seg(p,q,pen: .75pt+ink) = place(top+left, line(start: pt2(p),end: pt2(q),stroke: pen))
  let centered(x,y,a,sz: 9.5pt,wt: "regular",w: 20,fg:ink) = {
    place(top+left,dx:(x - w/2)*1mm,dy:(y - 2.5)*1mm,box(width: w*1mm,height:5mm)[
    #set text(size: sz,font:"Libertinus Serif",fill:fg,weight:wt)
    #show math.equation: set text(font:"New Computer Modern Math")
    #align(center+horizon)[#a]
    ])
  }
  let bead(x,y,kind) = {
    place(top+left,dx:(x - 0.85)*1mm,dy:(y - 0.85)*1mm,
      if kind=="seam" {rect(width:1.7mm,height:1.7mm,stroke:none,fill:ink)}
      else {circle(radius:.85mm,fill:if kind=="root" {ink} else {white},stroke: if kind=="root" {none} else {.78pt+ink})})
  }
  let sym-sign(a)=if a < 0 { $-$ } else if a==0 {$0$} else {$+$}
  let axis(t) = 77 + (t+1)*37
  let left-pt=(13,33)
  let right-pt=(47,33)
  let top-pt=(30,16)
  let bot-pt=(30,50)
  box(width: phase-width,height: phase-height,fill:white)[
    #seg((59,1),(59,62),pen:.5pt+pale)
    #centered(29,3.25,[(a) Two closed phase charts],sz:10.25pt,wt:"bold",w:57)
    #centered(108,3.25,[(b) Sign tests on a single chart],sz:10.25pt,wt:"bold",w:94)
    #centered(30,9.75,[$theta=pi\/2$],w:29)
    #centered(30,57,[$theta=3pi\/2$],w:30)
    #seg((13,33),(47,33),pen: .46pt+pale)
    #seg(top-pt,bot-pt,pen: .46pt+pale)
    #place(top+left,dx:13mm,dy:16mm,curve(
      curve.move((17mm,34mm)),curve.cubic((26.389mm,34mm),(34mm,26.389mm),(34mm,17mm)),
      curve.cubic((34mm,7.611mm),(26.389mm,0mm),(17mm,0mm)),stroke:1.17pt+ink))
    #place(top+left,dx:13mm,dy:16mm,curve(
      curve.move((17mm,0mm)),curve.cubic((7.611mm,0mm),(0mm,7.611mm),(0mm,17mm)),
      curve.cubic((0mm,26.389mm),(7.611mm,34mm),(17mm,34mm)),stroke:(paint:gray,thickness:1.1pt,dash:"dashed")))
    #bead(30,16,"seam")
    #bead(30,50,"seam")
    #place(top+left,dx:47mm,dy:33mm,polygon((0mm,-1.65mm),(-1.04mm,1.14mm),(1.04mm,1.14mm),fill:ink,stroke:none))
    #place(top+left,dx:13mm,dy:33mm,polygon((0mm,1.65mm),(-1.04mm,-1.14mm),(1.04mm,-1.14mm),fill:gray,stroke:none))
    #centered(6.7,33,$pi$,w:10)
    #centered(53.4,33,$0$,w:10)
    #centered(23,29,$s=-1$,w:14)
    #centered(37,29,$s=+1$,w:14)
    #centered(23,37,$t=0$,w:14,sz:9pt)
    #centered(37,37,$t=0$,w:14,sz:9pt)
    #centered(13.2,14,$t=-1$)
    #centered(46.8,14,$t=+1$)
    #centered(13.2,52,$t=+1$)
    #centered(46.8,52,$t=-1$)
    #centered(108,11,[$p=t (2t-1)^2, quad q=2t-1$],w:86,sz:10.5pt)
    #seg((77,24),(151,24))
    #centered(68,24,[$t$],w:12,sz:10pt)
    #centered(68,32,[$p$],w:12,sz:10pt)
    #centered(68,39,[$q$],w:12,sz:10pt)
    #for (t,sn) in checks.zip(signs) {
      let x=axis(t)
      if t in (-1,0,0.5,1) {
        seg((x,25.7),(x,42),pen:.39pt+pale)
        centered(x,18.6,if t==0.5 { $1\/2$ } else { if t == -1 {$-1$} else {if t==0 {$0$} else {$1$}} },w:8,sz:9.5pt)
      }
      bead(x,24,if calc.abs(t)==1 {"seam"} else if t in (0,0.5) {"root"} else {"cell"})
      for (y,i) in ((32,0),(39,1)) {
        let v=sn.at(i)
        if t in (-1,0,0.5,1) { place(top+left,dx:(x - 2)*1mm,dy:(y - 2)*1mm,rect(width:4mm,height:4mm,fill:white,stroke:none)) }
        centered(x,y,sym-sign(v),w:7,sz:10.5pt)
      }
    }
    #seg((63,44.2),(155,44.2),pen:.5pt+pale)
    #bead(66,49.5,"seam")
    #centered(74.3,49.5,[Seam],sz:9pt,w:13)
    #bead(85.3,49.5,"root")
    #centered(94,49.5,[Root],sz:9pt,w:11)
    #bead(104.5,49.5,"cell")
    #centered(130,49.5,[Open-cell representative],sz:9pt,w:47)
    #centered(109,57,[At $t=1\/2$, both vanish; only $q$ changes sign.],sz:9.7pt,w:93)
  ]
}



