#let issue = "$edition$".split("-").map(int)
#set document(title: "$print-title$", author: "Relative Infinity Project", date: datetime(year: issue.at(0), month: issue.at(1), day: issue.at(2)))
#set page(paper: "a4", margin: (x: 20mm, top: 17mm, bottom: 17mm),
  footer: context text(size: 8.5pt, fill: rgb("#48616a"))[Relative Infinity Project #h(1fr) $edition$ #h(12pt) #counter(page).display()])
#set text(font: "Libertinus Serif", size: $body-size$, fill: rgb("#1e3036"), lang: "en")
#set par(leading: 0.4em, spacing: 0.54em)
#show heading.where(level: 1): set text(font: "Noto Sans", size: 21pt)
#show heading.where(level: 2): set text(font: "Noto Sans", size: 13pt, fill: rgb("#175e61"))
#show heading.where(level: 3): set text(font: "Noto Sans", size: 11pt)
#show heading: set block(above: 0.85em, below: 0.38em)
#show raw.where(block: true): set text(font: "DejaVu Sans Mono", size: 8pt)
#show link: set text(fill: rgb("#175e61"))
#set table(inset: 5pt, stroke: 0.4pt + rgb("#b9c9c8"))
#show table.cell.where(y: 0): set text(weight: "bold")

$body$
