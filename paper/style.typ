#let navy=rgb("#14334b")
#let teal=rgb("#00746e")
#let ink=rgb("#192c3b")
#let muted=rgb("#466072")
#let sans=("DejaVu Sans","Noto Sans CJK SC")
#let paper(lang: "zh",body)={
  set page(paper:"a4",margin:(left:23mm,right:23mm,top:23mm,bottom:22mm))
  set text(font:("Libertinus Serif","Noto Serif CJK SC"),size:if lang=="zh" {11.1pt} else {11pt}, lang:lang,region:if lang=="zh" {"CN"} else {"US"},fill:ink)
  set par(justify:true,leading:if lang=="zh" {0.8em} else {0.61em},spacing:.96em)
  set math.equation(numbering:"(1)")
  show math.equation.where(block:true):set block(above:9pt,below:9pt)
  show heading:set text(font:sans,fill:navy)
  show heading.where(level:1):set text(size:16pt)
  show heading.where(level:2):set text(size:12pt,fill:teal)
  show heading:set block(above:15pt,below:9pt)
  show link:set text(fill:teal)
  show strong:set text(font:sans,fill:navy)
  set table(stroke:none,inset:(x:6pt,y:5pt),fill:(x,y)=>if y==0 {rgb("#e1eeef")} else if calc.odd(y) {rgb("#f1f5f6")})
  body
}
#let boxth(title,body)=block(width:100%,fill:rgb("#eff6f5"),stroke:(left:2pt+teal),inset:(x:12pt,y:9pt),above:11pt,below:11pt)[#text(font:sans,fill:teal,weight:700)[#title]#h(.7em)#body]
#let cap(body)=block(above:5pt,below:11pt)[#set par(leading:.56em)
#text(size:9.1pt,fill:muted)[#body]]
#let sub(body)=text(font:sans,size:9pt,weight:700,fill:teal)[#body]
#let ttl(body)=block(above:10pt,below:11pt)[#set par(leading:.55em,justify:false)
#text(font:sans,size:21pt,weight:700,fill:navy)[#body]]
#let pic(name)=image("../figures/"+name+".svg",width:100%)
#let cite(n,body,doi)=block(above:6pt,below:6pt)[#set par(leading:.46em,justify:false,hanging-indent:21pt)
#text(size:9.7pt)[#box(width:21pt)[[#n]]#body #link("https://doi.org/"+doi)[#doi]]]
