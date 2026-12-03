"""Stack the A/B heatmaps and panel C into one review figure (300 dpi)."""
import argparse
from pathlib import Path

from PIL import Image, ImageChops, ImageDraw, ImageFont
from matplotlib.font_manager import FontProperties, findfont


def trim_bottom(panel, padding):
    """Remove blank footer space left after moving the notes to the legend."""
    rgb = panel.convert("RGB")
    ink = ImageChops.difference(rgb, Image.new("RGB", rgb.size, "white")).getbbox()
    if ink is None:
        raise ValueError("Cannot combine an empty panel")
    return rgb.crop((0, 0, rgb.width, min(rgb.height, ink[3] + padding)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for argument in ("heatmaps", "upset", "output"):
        parser.add_argument(argument, type=Path)
    args = parser.parse_args()

    with Image.open(args.heatmaps) as heatmap_image, Image.open(args.upset) as upset_image:
        heatmaps = trim_bottom(heatmap_image, padding=55)
        upset = trim_bottom(upset_image, padding=60)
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
        draw.text((205, panel_c_top + round(upset_image.height * 0.035)), "C", font=font, fill="#142631")
        figure.save(args.output, dpi=(300, 300))


if __name__ == "__main__":
    main()
