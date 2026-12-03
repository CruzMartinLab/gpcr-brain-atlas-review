"""Stack the A/B heatmaps and panel C into one review figure (300 dpi)."""
import argparse
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont
from matplotlib.font_manager import FontProperties, findfont


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for argument in ("heatmaps", "upset", "output"):
        parser.add_argument(argument, type=Path)
    args = parser.parse_args()

    with Image.open(args.heatmaps) as heatmaps, Image.open(args.upset) as upset:
        left_margin, gap = 80, 20
        width = max(heatmaps.width + left_margin, upset.width + left_margin)
        height = heatmaps.height + gap + upset.height
        figure = Image.new("RGB", (width, height), "white")
        figure.paste(heatmaps, (left_margin, 0))
        panel_c_top = heatmaps.height + gap
        figure.paste(upset, (left_margin, panel_c_top))
        draw = ImageDraw.Draw(figure)
        draw.line((100, heatmaps.height, width - 100, heatmaps.height), fill="#ccd6da", width=3)
        font_path = findfont(FontProperties(family="DejaVu Sans", weight="bold"))
        font = ImageFont.truetype(font_path, size=65)
        draw.text((25, panel_c_top + 50), "C", font=font, fill="#142631")
        figure.save(args.output, dpi=(300, 300))


if __name__ == "__main__":
    main()
