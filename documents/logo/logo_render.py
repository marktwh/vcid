#!/usr/bin/env python3
"""Rasterise the vcid logo SVG geometry with PIL (same numbers as the SVG).
Deterministic twin for inspection; the SVG files remain the deliverable."""
from PIL import Image, ImageDraw, ImageFont
import math

S = 4  # px per SVG unit
BG = (252, 252, 251, 255)
INK = (29, 33, 38, 255)
GREY = (138, 143, 152, 255)
BLUE, GREEN, AMBER, RED = (47,111,178,255), (58,157,93,255), (224,165,38,255), (201,79,68,255)

def dashed_circle(d, cx, cy, r, w, dot_gap=18.0, dot_w=None):
    """stroke-dasharray '2 16' + round linecap == dots along the circle."""
    n = max(1, int(2 * math.pi * r / dot_gap))
    dw = dot_w if dot_w else w
    for i in range(n):
        a = 2 * math.pi * i / n
        x, y = cx + r * math.cos(a), cy + r * math.sin(a)
        d.ellipse([x - dw/2, y - dw/2, x + dw/2, y + dw/2], fill=GREY)

def ring(d, cx, cy, r, w, col):
    d.ellipse([cx - r, cy - r, cx + r, cy + r], outline=col, width=int(w))

def bead(d, cx, cy, r, col):
    d.ellipse([cx - r, cy - r, cx + r, cy + r], fill=col)

def draw_mark(d):
    # dashed twin first (behind), then solid ring on top -- draw order = z-order
    dashed_circle(d, 196*S, 170*S, 118*S, 7*S)
    ring(d, 172*S, 170*S, 128*S, 9*S, INK)
    bead(d, 128.3*S, 73.4*S, 15*S, BLUE)    # C twin
    bead(d, 78*S, 170*S, 15*S, RED)         # T twin
    bead(d, 128.3*S, 266.6*S, 15*S, AMBER)  # G twin
    bead(d, 172*S, 42*S, 23*S, BLUE)        # C
    bead(d, 282.9*S, 234*S, 23*S, GREEN)    # A
    bead(d, 61.1*S, 234*S, 23*S, AMBER)     # G

try:
    FONT = ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSansMono.ttf", 128*S)
except OSError:
    import glob
    cand = glob.glob("/usr/share/fonts/**/DejaVuSansMono.ttf", recursive=True)
    FONT = ImageFont.truetype(cand[0], 128*S)

# lockup
im = Image.new("RGBA", (680*S, 340*S), BG)
d = ImageDraw.Draw(im)
draw_mark(d)
d.text((352*S, 228*S), "vc", font=FONT, fill=INK, anchor="ls")   # SVG baseline
d.rounded_rectangle([516*S, 156*S, 527*S, 228*S], radius=5.5*S, fill=INK)
bead(d, 521.5*S, 137*S, 13*S, AMBER)
d.text((538*S, 228*S), "d", font=FONT, fill=INK, anchor="ls")
im.save("/workspace/repeats/documents/logo/vcid_logo_lockup.png")

# icon variant: draw on the same coord canvas, crop to the mark bbox, centre
# on a square canvas (mark bbox ~ x[35..318] y[15..303])
canvas = Image.new("RGBA", (680*S, 340*S), BG)
draw_mark(ImageDraw.Draw(canvas))
mark = canvas.crop((int(33*S), int(13*S), int(320*S), int(305*S)))
side = max(mark.size) + int(16*S)
im2 = Image.new("RGBA", (side, side), BG)
im2.paste(mark, ((side - mark.size[0])//2, (side - mark.size[1])//2), mark)
im2.save("/workspace/repeats/documents/logo/vcid_logo_icon.png")
print("rendered")
