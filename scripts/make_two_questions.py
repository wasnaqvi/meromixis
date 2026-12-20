"""Draw docs/figures/two_questions.svg, the README figure for the two questions.

Panel I: a cross-section of the atmosphere against equilibrium temperature. The cloud
deck at the cold trap thins as the planet warms, and water reaches the upper atmosphere.
Panel II: two columns of the same planet, mixed to the top and with a stable layer.
Ultraviolet light destroys ammonia above; carbon monoxide survives.

Gentle SMIL animation (rain, rising molecules, pulsing UV) plays in browsers, including
on GitHub; static renderers show the first frame. Run:

    python scripts/make_two_questions.py docs/figures/two_questions.svg
"""
import math
import random
import sys

random.seed(11)
W, H = 1600, 1150
NAVY = "#1f3561"
SERIF = "Georgia, 'Times New Roman', Times, serif"
out = []
a = out.append

# ------------------------------------------------------------------ defs
a(f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" '
  f'font-family="{SERIF}">')
a('''<defs>
  <linearGradient id="teq" x1="0" x2="1" y1="0" y2="0">
    <stop offset="0" stop-color="#284c86"/><stop offset="0.38" stop-color="#5f5a98"/>
    <stop offset="0.62" stop-color="#8f6386"/><stop offset="0.85" stop-color="#b4705e"/>
    <stop offset="1" stop-color="#c98d62"/>
  </linearGradient>
  <linearGradient id="sky" x1="0" x2="0" y1="0" y2="1">
    <stop offset="0" stop-color="#ffffff" stop-opacity="0.93"/>
    <stop offset="0.32" stop-color="#ffffff" stop-opacity="0.62"/>
    <stop offset="0.55" stop-color="#ffffff" stop-opacity="0.18"/>
    <stop offset="0.8" stop-color="#ffffff" stop-opacity="0"/>
  </linearGradient>
  <linearGradient id="bar" x1="0" x2="1">
    <stop offset="0" stop-color="#2f5a9e"/><stop offset="0.45" stop-color="#7a64a6"/>
    <stop offset="0.8" stop-color="#c98a64"/><stop offset="1" stop-color="#e0703e"/>
  </linearGradient>
  <linearGradient id="deckfade" x1="0" x2="1">
    <stop offset="0" stop-color="#fff"/><stop offset="0.38" stop-color="#fff"/>
    <stop offset="0.72" stop-color="#fff" stop-opacity="0.05"/><stop offset="1" stop-color="#fff" stop-opacity="0"/>
  </linearGradient>
  <mask id="deckmask"><rect x="60" y="120" width="1480" height="400" fill="url(#deckfade)"/></mask>
  <linearGradient id="rainfade" x1="0" x2="1">
    <stop offset="0" stop-color="#fff"/><stop offset="0.3" stop-color="#fff"/>
    <stop offset="0.5" stop-color="#fff" stop-opacity="0"/>
  </linearGradient>
  <mask id="rainmask"><rect x="60" y="120" width="1480" height="400" fill="url(#rainfade)"/></mask>
  <linearGradient id="column" x1="0" x2="0" y1="0" y2="1">
    <stop offset="0" stop-color="#eef0f7"/><stop offset="0.3" stop-color="#c9cce2"/>
    <stop offset="0.5" stop-color="#8d8fbd"/><stop offset="1" stop-color="#4f5592"/>
  </linearGradient>
  <filter id="soft" x="-20%" y="-60%" width="140%" height="220%"><feGaussianBlur stdDeviation="9"/></filter>
  <filter id="haze" x="-50%" y="-50%" width="200%" height="200%"><feGaussianBlur stdDeviation="22"/></filter>
  <filter id="grain" x="0" y="0" width="100%" height="100%">
    <feTurbulence type="fractalNoise" baseFrequency="0.75" numOctaves="2" seed="4"/>
    <feColorMatrix values="0 0 0 0 0.1  0 0 0 0 0.1  0 0 0 0 0.15  0 0 0 0.07 0"/>
  </filter>
  <clipPath id="p1"><rect x="60" y="130" width="1480" height="370" rx="18"/></clipPath>
  <clipPath id="cA"><rect x="60" y="720" width="700" height="300" rx="16"/></clipPath>
  <clipPath id="cB"><rect x="840" y="720" width="700" height="300" rx="16"/></clipPath>

  <g id="h2o">
    <circle cx="-7" cy="-7" r="4.6" fill="#ffffff" stroke="#2c8796" stroke-width="1.6"/>
    <circle cx="7" cy="-7" r="4.6" fill="#ffffff" stroke="#2c8796" stroke-width="1.6"/>
    <circle r="9.5" fill="#3a9aa8" stroke="#ffffff" stroke-width="2"/>
  </g>
  <g id="ch4">
    <circle cx="-8" cy="-8" r="4.4" fill="#ffffff" stroke="#3d3d3d" stroke-width="1.6"/>
    <circle cx="8" cy="-8" r="4.4" fill="#ffffff" stroke="#3d3d3d" stroke-width="1.6"/>
    <circle cx="-8" cy="8" r="4.4" fill="#ffffff" stroke="#3d3d3d" stroke-width="1.6"/>
    <circle cx="8" cy="8" r="4.4" fill="#ffffff" stroke="#3d3d3d" stroke-width="1.6"/>
    <circle r="8.5" fill="#444444" stroke="#ffffff" stroke-width="2"/>
  </g>
  <g id="nh3">
    <circle cx="0" cy="-12" r="4.6" fill="#ffffff" stroke="#5a479a" stroke-width="1.6"/>
    <circle cx="-10.5" cy="6.5" r="4.6" fill="#ffffff" stroke="#5a479a" stroke-width="1.6"/>
    <circle cx="10.5" cy="6.5" r="4.6" fill="#ffffff" stroke="#5a479a" stroke-width="1.6"/>
    <circle r="9" fill="#6b58b0" stroke="#ffffff" stroke-width="2"/>
  </g>
  <g id="co">
    <circle cx="-7" r="8" fill="#444444" stroke="#ffffff" stroke-width="2"/>
    <circle cx="8" r="8" fill="#d0573e" stroke="#ffffff" stroke-width="2"/>
  </g>
  <g id="frag">
    <circle cx="-9" cy="-5" r="6.5" fill="#6b58b0" stroke="#ffffff" stroke-width="1.6" opacity="0.8"/>
    <circle cx="6" cy="-12" r="4" fill="#ffffff" stroke="#5a479a" stroke-width="1.4" opacity="0.8"/>
    <circle cx="10" cy="5" r="4" fill="#ffffff" stroke="#5a479a" stroke-width="1.4" opacity="0.8"/>
    <circle cx="-2" cy="11" r="4" fill="#ffffff" stroke="#5a479a" stroke-width="1.4" opacity="0.8"/>
  </g>
</defs>''')
a(f'<rect width="{W}" height="{H}" fill="#fbfaf7"/>')


def text(x, y, s, size=30, fill=NAVY, anchor="start", weight=700, italic=False, halo=None):
    st = ' font-style="italic"' if italic else ""
    h = (f' stroke="{halo}" stroke-width="6" stroke-linejoin="round" paint-order="stroke"'
         if halo else "")
    a(f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{weight}" fill="{fill}" '
      f'text-anchor="{anchor}"{st}{h}>{s}</text>')


def mol(kind, x, y, s=1.0, bob=True):
    """A molecule that drifts a few pixels, out of step with its neighbours."""
    a(f'<g transform="translate({x},{y}) scale({s})"><g>')
    a(f'<use href="#{kind}"/>')
    if bob:
        d = random.uniform(5, 9)
        dx, dy = random.uniform(-3, 3), random.uniform(-5, -2)
        a(f'<animateTransform attributeName="transform" type="translate" '
          f'values="0,0;{dx:.1f},{dy:.1f};0,0" dur="{d:.1f}s" begin="-{random.uniform(0, d):.1f}s" '
          'repeatCount="indefinite"/>')
    a('</g></g>')


def riser(kind, x, y0, y1, dur, begin, fade_at=0.8, pop=False):
    """A molecule carried upward from y0 to y1, fading out at the end of its trip."""
    a(f'<g transform="translate({x},{(y0 + y1) / 2:.0f})">')
    a(f'<use href="#{kind}"/>')
    a(f'<animateTransform attributeName="transform" type="translate" values="{x},{y0};{x},{y1}" '
      f'dur="{dur}s" begin="{begin}s" repeatCount="indefinite"/>')
    a(f'<animate attributeName="opacity" values="0;1;1;0" keyTimes="0;0.12;{fade_at};1" '
      f'dur="{dur}s" begin="{begin}s" repeatCount="indefinite"/>')
    a('</g>')


def breakup(x, y0, y1, dur, begin):
    """Ammonia carried up into the ultraviolet, split into N and H, and lost out the top."""
    t = f'dur="{dur}s" begin="{begin}s" repeatCount="indefinite"'
    a('<g>')
    a('<use href="#nh3"/>')
    a(f'<animateTransform attributeName="transform" type="translate" values="{x},{y0};{x},{y1};{x},{y1}" '
      f'keyTimes="0;0.45;1" {t}/>')
    a(f'<animate attributeName="opacity" values="0;1;1;0;0" keyTimes="0;0.1;0.45;0.47;1" {t}/>')
    a('</g>')
    # a brief flash where the bond breaks
    a(f'<circle cx="{x}" cy="{y1}" r="16" fill="#e8d4ff" opacity="0">')
    a(f'<animate attributeName="opacity" values="0;0;0.9;0;0" keyTimes="0;0.44;0.47;0.56;1" {t}/>')
    a(f'<animate attributeName="r" values="6;6;20;26;26" keyTimes="0;0.44;0.5;0.56;1" {t}/></circle>')
    # the pieces fly apart and drift up and out of the column
    for r, fill, stroke, (dx, dy) in ((6.5, "#6b58b0", "#ffffff", (-14, -70)), (4, "#ffffff", "#5a479a", (22, -95)),
                                      (4, "#ffffff", "#5a479a", (34, -40)), (4, "#ffffff", "#5a479a", (-34, -105))):
        a(f'<circle r="{r}" fill="{fill}" stroke="{stroke}" stroke-width="1.5" opacity="0">')
        a(f'<animateTransform attributeName="transform" type="translate" '
          f'values="{x},{y1};{x},{y1};{x + dx},{y1 + dy}" keyTimes="0;0.47;1" {t}/>')
        a(f'<animate attributeName="opacity" values="0;0;1;0" keyTimes="0;0.46;0.5;1" {t}/></circle>')


def wavy(y, x0, x1, amp=7, k=0.006, phase=0.0, color="#ffffff", op=0.22, width=2.2):
    pts = []
    for x in range(int(x0), int(x1) + 1, 20):
        pts.append(f"{x},{y + amp * math.sin(k * x + phase):.1f}")
    a(f'<polyline points="{" ".join(pts)}" fill="none" stroke="{color}" stroke-opacity="{op}" '
      f'stroke-width="{width}"/>')


def badge(cx, y, n, label, color):
    a(f'<circle cx="{cx - 0}" cy="{y}" r="22" fill="{color}"/>')
    text(cx, y + 10, str(n), size=28, fill="#ffffff", anchor="middle")
    text(cx + 32, y + 11, label, size=32, fill=color)


# ------------------------------------------------------------------ panel I
text(60, 58, "I · Where does water slip past the cold trap?", size=36)
badge(110, 100, 1, "Trap holds", "#2f6fcf")
badge(650, 100, 2, "Trap leaks", "#7a5a9a")
badge(1190, 100, 3, "Trap broken", "#c0831a")

a('<g clip-path="url(#p1)">')
a('<rect x="60" y="130" width="1480" height="370" fill="url(#teq)"/>')
a('<rect x="60" y="130" width="1480" height="370" fill="url(#sky)"/>')
for cx, cy, rx in ((1300, 230, 170), (1050, 300, 120), (1460, 330, 110)):    # warm haze
    a(f'<ellipse cx="{cx}" cy="{cy}" rx="{rx}" ry="{rx * 0.45:.0f}" fill="#ffffff" opacity="0.28" filter="url(#haze)"/>')
for i, y in enumerate((205, 255, 372, 420, 462)):
    wavy(y, 60, 1540, amp=6 + i, phase=i * 1.3)

# the cloud deck that marks the cold trap, thinning as the planet warms
deck = []
for x in range(60, 1541, 20):
    deck.append((x, 330 + 9 * math.sin(0.011 * x) - 0.012 * (x - 60)))
top = " ".join(f"{x},{y - 20 + 5 * math.sin(0.05 * x):.1f}" for x, y in deck)
bot = " ".join(f"{x},{y + 20 + 6 * math.sin(0.043 * x + 1):.1f}" for x, y in reversed(deck))
a(f'<g mask="url(#deckmask)"><polygon points="{top} {bot}" fill="#ffffff" filter="url(#soft)"/>'
  f'<polygon points="{top} {bot}" fill="#ffffff" opacity="0.55"/></g>')

# rain under the deck where the trap holds
a('<g mask="url(#rainmask)" stroke="#dfe7f5" stroke-opacity="0.75" stroke-width="2" stroke-linecap="round">')
a('<g>')
for _ in range(70):
    x, y = random.uniform(80, 820), random.uniform(345, 470)
    a(f'<line x1="{x:.0f}" y1="{y:.0f}" x2="{x - 5:.0f}" y2="{y + 17:.0f}"/>')
a('<animateTransform attributeName="transform" type="translate" values="0,-8;-3,10" dur="0.9s" repeatCount="indefinite"/>')
a('</g></g>')

# water below the deck, everywhere
for x in range(115, 1520, 118):
    mol("h2o", x + random.uniform(-25, 25), random.choice((405, 445, 470)) + random.uniform(-12, 12))
# water above the deck: scarce where the trap holds, plentiful where it is broken
for x, y in ((560, 255), (760, 232), (860, 278), (950, 205), (1030, 262), (1120, 222), (1180, 282),
             (1255, 190), (1320, 250), (1395, 210), (1460, 270), (1500, 180), (1215, 160), (1420, 155)):
    mol("h2o", x, y)
# methane is seen above the clouds at every temperature
for x, y in ((150, 250), (340, 222), (470, 278), (690, 190), (980, 160), (1350, 290), (1100, 300)):
    mol("ch4", x, y, 0.95)
# water carried up: stopped at the trap on the left, through it on the right
for x, b in ((260, 0.0), (470, 2.1), (640, 1.0)):
    riser("h2o", x, 470, 340, 4.2, b, fade_at=0.7)
for x, b in ((900, 0.5), (1150, 2.4), (1390, 1.3)):
    riser("h2o", x, 480, 175, 6.0, b, fade_at=0.85)
a(f'<rect x="60" y="130" width="1480" height="370" filter="url(#grain)"/>')
a('</g>')
text(88, 178, "Upper atmosphere, seen by JWST", size=31)
text(88, 322, "Cold trap", size=31, halo="#ffffff")
text(88, 487, "Water-rich envelope", size=31, fill="#ffffff")

# temperature bar and planets with published spectra
a('<rect x="60" y="500" width="1480" height="46" fill="url(#bar)"/>')


def xT(T):
    return 60 + (T - 230) / 150 * 1480


for T in (250, 300, 350):
    text(xT(T), 532, f"{T} K", size=27, fill="#ffffff", anchor="middle")
a('<text x="1525" y="533" font-size="30" font-weight="700" fill="#ffffff" text-anchor="end" font-style="italic">T<tspan font-size="19" dy="6">eq</tspan></text>')
for name, T, col, note in (("K2-18 b", 258, "#2f6fcf", "no water seen"), ("TOI-270 d", 352, "#c0831a", "water seen")):
    a(f'<circle cx="{xT(T):.0f}" cy="562" r="8" fill="#fbfaf7" stroke="{col}" stroke-width="3"/>')
    text(xT(T), 600, name, size=29, fill="#555555", anchor="middle")
    text(xT(T), 628, note, size=22, fill="#777777", anchor="middle", weight=400, italic=True)

# ------------------------------------------------------------------ panel II
text(60, 690, "II · Can a stable layer hide ammonia?", size=36)


def column(x0, layered):
    clip = "cB" if layered else "cA"
    a(f'<g clip-path="url(#{clip})">')
    a(f'<rect x="{x0}" y="720" width="700" height="300" fill="url(#column)"/>')
    for i, y in enumerate((770, 880, 950, 990)):
        wavy(y, x0, x0 + 700, amp=4, phase=i, op=0.18)
    # cloud deck
    pts_t = " ".join(f"{x},{812 + 5 * math.sin(0.04 * x):.1f}" for x in range(x0, x0 + 701, 20))
    pts_b = " ".join(f"{x},{842 + 5 * math.sin(0.05 * x + 1):.1f}" for x in range(x0 + 700, x0 - 1, -20))
    a(f'<polygon points="{pts_t} {pts_b}" fill="#ffffff" filter="url(#soft)"/>')
    if layered:   # the stable layer: dense, finely stratified, and slow
        a(f'<rect x="{x0}" y="860" width="700" height="62" fill="#2e2a5c" opacity="0.38"/>')
        for y in range(866, 920, 8):
            wavy(y, x0, x0 + 700, amp=1.5, k=0.02, phase=y, op=0.3, width=1.2)
    # convection: tall cells that cross the cloud deck when mixed; under a layer, short
    # cells below it and a separate cell above it, with nothing carried across
    tag = "B" if layered else "A"
    if layered:
        cells = [(x0 + 130, 930, 1008, 55, ("nh3", "co", "nh3"), 5.5),
                 (x0 + 345, 930, 1008, 55, ("nh3", "nh3", "co"), 6.0),
                 (x0 + 560, 930, 1008, 55, ("co", "nh3", "nh3"), 5.2),
                 (x0 + 300, 748, 850, 70, ("co", "ch4", "co"), 7.0)]
    else:
        cells = [(x0 + 170, 752, 1008, 62, ("nh3", "co", "nh3", "nh3"), 9.0),
                 (x0 + 500, 752, 1008, 62, ("nh3", "nh3", "co", "nh3"), 9.5)]
    for k, (cx, top, bot, rx, riders, dur) in enumerate(cells):
        h = (bot - top) / 2
        pid = f"cell{tag}{k}"
        a(f'<path id="{pid}" d="M{cx - rx},{top + h} a{rx},{h} 0 1 1 {2 * rx},0 a{rx},{h} 0 1 1 {-2 * rx},0" '
          'fill="none" stroke="#ffffff" stroke-opacity="0.4" stroke-width="2.4" stroke-dasharray="10 8">')
        a('<animate attributeName="stroke-dashoffset" values="0;-36" dur="1.6s" repeatCount="indefinite"/></path>')
        for j, kind in enumerate(riders):
            a(f'<g><use href="#{kind}"/><animateMotion dur="{dur}s" begin="-{dur * j / len(riders):.2f}s" '
              f'repeatCount="indefinite"><mpath href="#{pid}"/></animateMotion></g>')
    # ultraviolet from the host star, pulsing
    for i, (dx, dy) in enumerate(((-150, 70), (-80, 95), (-10, 80))):
        sx, sy = x0 + 668, 742
        ex, ey = x0 + 560 + dx, 735 + dy
        n, pts = 8, []
        for j in range(n + 1):
            t = j / n
            px, py = sx + (ex - sx) * t, sy + (ey - sy) * t
            off = (5 if j % 2 else -5) if 0 < j < n else 0
            L = math.hypot(ex - sx, ey - sy)
            pts.append(f"{px - off * (ey - sy) / L:.1f},{py + off * (ex - sx) / L:.1f}")
        a(f'<polyline points="{" ".join(pts)}" fill="none" stroke="#8a4fd0" stroke-width="2.4" '
          'stroke-linejoin="round">')
        a(f'<animate attributeName="opacity" values="0.25;1;0.25" dur="2.4s" begin="{i * 0.5}s" '
          'repeatCount="indefinite"/></polyline>')
    a(f'<circle cx="{x0 + 692}" cy="726" r="30" fill="#e07a5a" opacity="0.6" filter="url(#soft)"/>')
    a(f'<circle cx="{x0 + 692}" cy="726" r="20" fill="#d9694a"/>')
    text(x0 + 684, 790, "UV", size=26, fill="#8a4fd0", anchor="end")
    # ammonia and carbon monoxide
    deep = [(x0 + 250, 990), (x0 + 440, 1000), (x0 + 665, 975)]
    for x, y in deep:
        mol("nh3", x, y)
    for x, y in ((x0 + 40, 990),):
        mol("co", x, y)
    if layered:
        for x, y in ((x0 + 90, 770), (x0 + 230, 745), (x0 + 330, 790), (x0 + 470, 760)):
            mol("co", x, y)
        mol("ch4", x0 + 160, 790, 0.9)
        # a rare molecule that creeps into the layer, and is lost there
        riser("nh3", x0 + 470, 935, 868, 14.0, 0.0, fade_at=0.6)
    else:
        for x, y in ((x0 + 330, 785), (x0 + 610, 900), (x0 + 330, 900)):
            mol("nh3", x, y)
        for x, y in ((x0 + 470, 790), (x0 + 60, 900)):
            mol("co", x, y)
        mol("ch4", x0 + 200, 740, 0.9)
        for x, b in ((x0 + 250, 0.0), (x0 + 430, 2.3), (x0 + 560, 4.1)):
            breakup(x, 830, 760, 6.0, b)

    a(f'<rect x="{x0}" y="720" width="700" height="300" filter="url(#grain)"/>')
    a('</g>')
    text(x0 + 24, 832, "cloud deck", size=24, halo="#ffffff", weight=400, italic=True)
    if layered:
        text(x0 + 24, 900, "stable layer", size=27, fill="#ffffff")


a('<g transform="translate(0,32)">')
text(410, 712, "Mixed to the top", size=28, fill="#5a6070", anchor="middle")
text(1190, 712, "With a stable layer", size=28, fill="#5a6070", anchor="middle")
column(60, False)
column(840, True)
text(410, 1056, "ammonia reaches the upper atmosphere", size=25, fill="#3c7a4e", anchor="middle", weight=400, italic=True)
text(1190, 1056, "ammonia hidden; carbon monoxide still seen", size=25, fill="#b04a33", anchor="middle", weight=400, italic=True)

# ------------------------------------------------------------------ legend
x = 430
for kind, name in (("h2o", "water"), ("ch4", "methane"), ("nh3", "ammonia"), ("co", "carbon monoxide")):
    a(f'<use href="#{kind}" transform="translate({x},1094)"/>')
    text(x + 22, 1102, name, size=24, fill="#555555", weight=400)
    x += 60 + 14 * len(name)
a('</g>')

a('</svg>')
open(sys.argv[1], "w").write("\n".join(out))
