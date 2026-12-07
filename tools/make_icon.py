"""Uygulama simgesini (build/icon.ico) çizer. Pillow gerektirir."""
from pathlib import Path

from PIL import Image, ImageDraw

ROOT = Path(__file__).resolve().parents[1]


def draw(size):
    s = 4 * size  # kenar yumuşatma için büyük çiz, sonra küçült
    im = Image.new("RGBA", (s, s), (0, 0, 0, 0))
    d = ImageDraw.Draw(im)
    d.rounded_rectangle([0, 0, s - 1, s - 1], radius=int(s * .28), fill=(51, 140, 237, 255))
    pts = []
    for i in range(41):
        t = i / 40
        x = .22 + .56 * t
        y = .69 - .45 * (3 * t * t - 2 * t * t * t) * 1.0
        pts.append((x * s, y * s))
    d.line(pts, fill="white", width=int(s * .08), joint="curve")
    r = s * .11
    cx, cy = .63 * s, .47 * s
    d.ellipse([cx - r, cy - r, cx + r, cy + r], fill=(231, 102, 36, 255), outline="white", width=int(s * .05))
    return im.resize((size, size), Image.LANCZOS)


def main():
    (ROOT / "build").mkdir(exist_ok=True)
    big = draw(256)
    big.save(ROOT / "build" / "icon.ico", sizes=[(16, 16), (24, 24), (32, 32), (48, 48), (64, 64), (128, 128), (256, 256)])


if __name__ == "__main__":
    main()
