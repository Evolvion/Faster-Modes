#!/usr/bin/env python3
"""Regenerate the original vector diagrams from the equations in the paper.

Requires ReportLab with its bundled Bitstream Vera fonts. No external data.
"""
from pathlib import Path
from math import asin, cos, degrees, pi, sin, sqrt
import reportlab
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

HERE = Path(__file__).resolve().parent
INK, TEAL, CLAY, MUTED = "#142D3C", "#007669", "#AD471F", "#455965"
GRID, LIGHT, WHITE = "#D2DFE1", "#E6F3F0", "#FFFFFF"
for name, filename in (("Vera", "Vera.ttf"), ("VeraBold","VeraBd.ttf")):
    pdfmetrics.registerFont(TTFont(name,str(Path(reportlab.__file__).parent/"fonts"/filename)))


class Plot:
    def __init__(self, path, title, size):
        self.c = Canvas(str(HERE/path), pagesize=size, invariant=1, initialFontName="Vera")
        self.c.setTitle(title)
        self.c.setAuthor("Jan Vorel")
        self.c.setCreator("Scalar-Gauss-Bonnet / figures.py")
        self.c.setLineCap(1)
        self.c.setLineJoin(1)

    def text(self, x, y, msg, size=8.3, col=MUTED, align="mid", bold=False):
        self.c.setFont("VeraBold" if bold else "Vera", size)
        self.c.setFillColor(HexColor(col))
        {"mid": self.c.drawCentredString, "left": self.c.drawString,
         "right": self.c.drawRightString}[align](x, y, msg)

    def path(self, pts, col=GRID, width=.6, dash=()):
        it = iter(pts)
        path = self.c.beginPath()
        path.moveTo(*next(it))
        for pt in it:
            path.lineTo(*pt)
        self.c.setLineWidth(width)
        self.c.setStrokeColor(HexColor(col))
        self.c.setDash(list(dash))
        self.c.drawPath(path)
        self.c.setDash([])

    def dot(self, x, y, size=2.9, fill=CLAY, edge=WHITE, lw=.8):
        self.c.setLineWidth(lw)
        self.c.setFillColor(HexColor(fill))
        self.c.setStrokeColor(HexColor(edge))
        self.c.circle(x,y,size,fill=1,stroke=1)

    def save(self):
        self.c.showPage()
        self.c.save()


def frames(p, x0, width, xr, yr, xticks, yticks):
    y0, height = 30, 104
    def coords(x,y):
        return (x0 + width*(x-xr[0])/(xr[1]-xr[0]),
                y0 + height*(y-yr[0])/(yr[1]-yr[0]))
    for x,label in xticks:
        a,b = coords(x, yr[0])
        p.path([(a,b),(a,b+height)])
        p.text(a,b-11,label,7.6)
    for y,label in yticks:
        a,b = coords(xr[0],y)
        p.path([(a,b),(a+width,b)])
        p.text(a-5,b-2.7,label,7.6,align="right")
    p.path([(x0,y0+height),(x0,y0),(x0+width,y0)], MUTED,.7)
    return coords


def intersections():
    p = Plot("paper/conics.pdf","Zero through four prescribed transverse directions",(464,115))
    # Groups are angles on the normalized conic. Each group determines one
    # homogeneous linear form, with the line at infinity for an empty group.
    panels = [((),()), ((45,),()), ((135,312),()), ((120,215),(10,)),
              ((23,205),(114,287))]
    for j,groups in enumerate(panels):
        x, y, radius = 46.4+92.8*j, 51, 30
        def unit(deg):
            return cos(deg*pi/180),sin(deg*pi/180)
        def xy(a,b):
            return x+radius*a,y+radius*b
        if j:
            p.path([(x-46.4,8),(x-46.4,108)],GRID,.6)
        p.text(x,101, str(j)+(" point" if j==1 else " points"),9.2,INK,bold=True)
        p.dot(x,y,radius,WHITE,TEAL,1.35)
        p.dot(x,y,1,GRID,GRID,.3)
        roots = []
        for i,group in enumerate(groups):
            if not group:
                continue
            a,b = unit(group[0])
            c,d = unit(group[-1])
            if len(group) == 1:
                centre = a,b
                dx,dy = .67*b,-.67*a
                dash = (2.5,1.5)
            else:
                centre = (a+c)/2,(b+d)/2
                dx,dy = .63*(a-c),.63*(b-d)
                dash = ()
            p.path([xy(centre[0]+s*dx,centre[1]+s*dy) for s in (-1,1)],INK,1.05,dash)
            roots.extend(group)
        for t in roots:
            p.dot(*xy(*unit(t)),3.6)
        p.text(x,3,["No finite line","Tangent","Chord","Chord + tangent","Two chords"][j],7.9)
    p.save()


def horizon():
    p = Plot("paper/horizon.pdf","Angular speeds and kinetic sign on the regular horizon branch",(464,176))
    p.text(9,164,"A",9,TEAL,"left",True)
    p.text(24,164,"Faster tangential phase speed",9.6,INK,"left",True)
    p.text(245,164,"B",9,TEAL,"left",True)
    p.text(260,164,"Two distinct thresholds",9.6,INK,"left",True)
    p.path([(231,6),(231,171)],GRID,.6)
    labels = [(x,f"{x:g}") for x in (1,1.25,1.5,1.75,2)]
    for x in (26,264):
        p.c.setFillColor(HexColor("#FAEDE6"))
        p.c.rect(x+94,30,94,104,fill=1,stroke=0)
        p.text(x+94,3,"Horizon parameter  c",8.3)
    left = frames(p,26,188,(1,2),(.8,6.1),labels,[(i,str(i)) for i in range(1,7)])
    right = frames(p,264,188,(1,2),(-.45,1.05),labels,
                   [(x,str(x).replace("-","−")) for x in (-.4,0,.2,.4,.6,.8,1)])
    for x in (26,264):
        p.path([(x+94,30),(x+94,134)],CLAY,.9,(1.8,2))
    def legend(x,msg,col,dash=(),dot=False):
        if dot:
            p.dot(x+7,149,3,col)
        else:
            p.path([(x,149),(x+16,149)],col,1.6,dash)
        p.text(x+21,146,msg,8.0,align="left")
    legend(26,"Horizon limit",TEAL)
    legend(114,"Photon sphere",INK,dot=True)
    legend(264,"Slow speed²",CLAY)
    legend(355,"Kinetic factor",TEAL,(4,2))
    def fast(c):
        return sqrt(c*(3*c-1+sqrt((c-1)*(c+23)))/(2*(2-c)))
    def slow(c):
        return 2*c*(3-2*c)/(3*c-1+sqrt((c-1)*(c+23)))
    cs = [1+(j/600)**2 for j in range(601)]
    pts = [left(c,fast(c)) for c in cs[:-1] if fast(c)<6.08]
    p.path(pts,TEAL,1.8)
    x,y = pts[-1]
    p.path([(x-2.7,y-4),(x,y),(x+2.2,y-4)],TEAL,1.3)
    p.path([right(1,0),right(2,0)],MUTED,.85)
    p.path([right(c,slow(c)) for c in cs],CLAY,1.8)
    p.path([right(c,2/c-1) for c in cs],TEAL,1.7,(4,2))
    p.dot(*right(1.5,0),3.1)
    p.dot(*right(2,0),2.6,WHITE,TEAL,1.1)
    p.dot(*right(2,-.4),2.6,WHITE,CLAY,1.1)
    p.text(*right(1.735,.78),"Loss of",8,CLAY,bold=True)
    p.text(*right(1.735,.64),"hyperbolicity",8,CLAY,bold=True)
    # Compute the photon values from the same independent integration as the table.
    from checks.black_holes import SAMPLES, solution, horizon as horizon_roots
    for g in SAMPLES:
        c = horizon_roots(g)[0]
        p.dot(*left(c,solution(g).fast),2.75,INK)
    p.save()


def dilatonic_scales():
    from checks.dilaton import grid, solve, turning
    p = Plot("paper/dilaton.pdf", "Dilatonic mass minimum and first tangential zero", (464,176))
    for x,letter,title,label in [
            (8,"A","Mass above the minimum","Excess relative to minimum mass (%)"),
            (244,"B","First tangential zero","Areal width in horizon radii (%)")]:
        p.text(x,164,letter,9,TEAL,"left",True)
        p.text(x+15,164,title,9.6,INK,"left",True)
        p.text(x+26,146,label,8.2,align="left")
    p.path([(233,6),(233,171)],GRID,.6)
    pmin, minimum = turning(2)
    samples = [(2/(1+pval),solve(1,pval,2)) for pval in grid() if pval <= 88/240]
    cmin = 2/(1+pmin)
    bounds = (1.46,2.)
    ticks = [(i/10,f"{i/10:.1f}") for i in range(15,21)]
    for x in (34,265):
        start = x+185*(cmin-bounds[0])/(2-bounds[0])
        p.c.setFillColor(HexColor(LIGHT))
        p.c.rect(start,30,x+185-start,104,fill=1,stroke=0)
        p.text(x+92.5,3,"Horizon parameter  c",8.3)
    mass = frames(p,34,185,bounds,(-.008,.14),ticks,
                  [(i/100,f"{i/100:.2f}") for i in (0,4,8,12)])
    layer = frames(p,265,185,bounds,(-.04,.74),ticks,
                   [(i/10,f"{i/10:.1f}") for i in (0,2,4,6)])
    for panel in (mass,layer):
        x,_ = panel(1.5,0)
        p.path([(x,30),(x,134)],CLAY,.9,(2.5,2))
    heights = [(c,100*(r.mass/minimum.mass-1)) for c,r in samples]
    widths = [(c,100*(r.edge-1)) for c,r in samples if c>=1.5]
    p.path([mass(c,v) for c,v in heights],INK,1.65)
    p.path([layer(c,v) for c,v in widths],TEAL,1.8)
    onset = 100*(solve(1,1/3,2).mass/minimum.mass-1)
    p.dot(*mass(1.5,onset),3,CLAY)
    p.text(*mass(1.522,.083),"Onset",8.1,CLAY,"left",True)
    p.text(*mass(1.522,.069),f"{onset:.4f}%",8.1,CLAY,"left")
    p.dot(*mass(cmin,0),3,TEAL)
    p.path([mass(cmin,.007),mass(cmin+.025,.031),mass(cmin+.044,.031)],TEAL,.75)
    p.text(*mass(cmin+.055,.027),"Minimum",8.,TEAL,"left",True)
    p.text(*mass(1.86,.112),"Short branch",8,TEAL,bold=True)
    p.dot(*layer(1.5,0),3,CLAY)
    p.text(*layer(1.95,.49),f"{widths[-1][1]:.4f}%",8.2,TEAL,"right",True)
    p.path([layer(1.953,.523),layer(1.989,.635)],TEAL,.8)
    for panel,series,col in ((mass,heights,INK),(layer,widths,TEAL)):
        p.dot(*panel(*series[-1]),2.65,WHITE,col,1.1)
    p.save()


if __name__ == "__main__":
    intersections()
    horizon()
    dilatonic_scales()
