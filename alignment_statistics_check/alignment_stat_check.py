#!/usr/bin/env python3

import argparse
import os
import pysam
from PIL import Image, ImageDraw
import numpy as np
import pyensembl


def draw_rotated_text(image, angle, xy, text, fill, *args, **kwargs):
    """From: https://stackoverflow.com/a/45405131
        Draw text at an angle into an image, takes the same arguments
        as Image.text() except for:

    :param image: Image to write text into
    :param angle: Angle to write text at
    """
    # get the size of our image
    width, height = image.size
    max_dim = max(width, height)

    # build a transparency mask large enough to hold the text
    mask_size = (max_dim * 2, max_dim * 2)
    mask = Image.new("L", mask_size, 0)

    # add text to mask
    draw = ImageDraw.Draw(mask)
    draw.text((max_dim, max_dim), text, 255, *args, **kwargs)

    if angle % 90 == 0:
        # rotate by multiple of 90 deg is easier
        rotated_mask = mask.rotate(angle)
    else:
        # rotate an an enlarged mask to minimize jaggies
        bigger_mask = mask.resize((max_dim * 8, max_dim * 8), resample=Image.BICUBIC)
        rotated_mask = bigger_mask.rotate(angle).resize(
            mask_size, resample=Image.LANCZOS
        )

    # crop the mask to match image
    mask_xy = (max_dim - xy[0], max_dim - xy[1])
    b_box = mask_xy + (mask_xy[0] + width, mask_xy[1] + height)
    mask = rotated_mask.crop(b_box)

    # paste the appropriate color, with the text transparency mask
    color_image = Image.new("RGBA", image.size, fill)
    image.paste(color_image, mask)


def calculate_average_readless_refs(readless_ref_data: dict):
    total_readless_refs = 0
    for bam_file_path in readless_ref_data.keys():
        total_readless_refs += readless_ref_data[bam_file_path]
    return total_readless_refs / len(readless_ref_data)


def calculate_continuous_uncovered_regions(hit_maps: dict):
    uncovered_regions = []
    overall_hit_map = np.zeros(len(hit_maps[next(iter(hit_maps.keys()))]))
    for value in hit_maps.values():
        overall_hit_map += np.asarray(value)
    region_started = False
    current_region = [0, 0]
    for index, value in enumerate(overall_hit_map):
        if not region_started and value == 0:
            region_started = True
            current_region[0] = index
        elif region_started and (value > 0 or index == len(overall_hit_map) - 1):
            region_started = False
            current_region[1] = index - 1
            uncovered_regions.append(current_region)
            current_region = [0, 0]

    return uncovered_regions


def fetch_gene_from_ensembl(summary_dict: dict, hg: pyensembl.EnsemblRelease):
    gene_start, gene_end = summary_dict["gene_position"].split("-")
    if gene_start.startswith("c"):
        print("Detected complement reference genome used. Converting...")
        gene_start, gene_end = gene_end, gene_start
        gene_end = int(gene_end[1:])
        gene_start = int(gene_start)
    else:
        gene_start = int(gene_start)
        gene_end = int(gene_end)
    print(
        "Using gene on chromosome {0} starting at {1} ending at {2}.".format(
            summary_dict["chromosome"], gene_start, gene_end
        )
    )
    genes = hg.genes_at_locus(
        contig=summary_dict["chromosome"], position=gene_start, end=gene_end
    )
    if len(genes) > 1:
        print("Found more than one gene at similar positions. Selecting first one...")
    return genes[0]


def download_ensembl_data(release_num=107) -> pyensembl.EnsemblRelease:
    print(
        "Downloading Ensembl release number {0} for the human genome...".format(
            release_num
        )
    )
    data = pyensembl.EnsemblRelease(release_num, species=pyensembl.species.human)
    data.download()
    data.index()
    print(
        "Done downloading Ensembl release number {0} for the human genome...".format(
            release_num
        )
    )
    return data


def count_readless_ref_many(bam_directory: str, reference_name: str = None):
    hit_maps = {}
    coverage_maps = {}
    uncovered_counts = {}
    reference_length = 0
    for item in os.listdir(bam_directory):
        item_path = os.path.join(bam_directory, item)
        if not (os.path.isfile(item_path) and os.path.splitext(item)[1] == ".bam"):
            continue
        (
            hit_maps[item_path],
            coverage_maps[item_path],
            reference_length,
            reference_name,
        ) = count_readless_ref(item_path, reference_name)
        uncovered_counts[item_path] = reference_length - sum(hit_maps[item_path])
    return hit_maps, reference_length, uncovered_counts, coverage_maps, reference_name


def gen_heatmap(
    reference_name: str,
    coverage_maps: dict,
    dimension: tuple[int, int],
    thickness_portion: float,
    output_path: str,
    heat_color: tuple[int, int, int] = (255, 50, 50),
    existence_color: tuple[int, int, int] = (50, 255, 50),
):
    heat_values = None
    max_depth = 0
    for coverage_flags in coverage_maps.values():
        if heat_values is None:
            heat_values = [0] * len(coverage_flags)
        for i in range(len(heat_values)):
            heat_values[i] = heat_values[i] + coverage_flags[i]
            if heat_values[i] > max_depth:
                max_depth = heat_values[i]
    for i in range(len(heat_values)):
        heat_values[i] = (heat_values[i] / max_depth) * 255
    with Image.new("RGBA", (len(heat_values), 1), (255, 255, 255, 0)) as heat_layer:
        draw_heat_layer = ImageDraw.Draw(heat_layer)
        for heat_val_ind in range(len(heat_values)):
            heat_val = heat_values[heat_val_ind]
            draw_heat_layer.point(
                (heat_val_ind, 0),
                (heat_color[0], heat_color[1], heat_color[2], round(heat_val)),
            )
        with Image.new(
            "RGBA", (len(heat_values), 1), (255, 255, 255, 0)
        ) as absolute_layer:
            draw_abs_layer = ImageDraw.Draw(absolute_layer)
            for heat_val_ind in range(len(heat_values)):
                abs_val = 255 if heat_values[heat_val_ind] > 0 else 0
                draw_abs_layer.point(
                    (heat_val_ind, 0),
                    (
                        existence_color[0],
                        existence_color[1],
                        existence_color[2],
                        abs_val,
                    ),
                )
            with Image.new("RGB", dimension, (255, 255, 255)) as main_layer:
                padding = (0.1 * dimension[0]) / 2
                y_level = dimension[1] * 0.15
                heat_thickness_pxl = round(dimension[1] * thickness_portion)
                main_layer_draw = ImageDraw.Draw(main_layer)

                main_layer_draw.line(
                    (padding, y_level, dimension[0] - padding, y_level), (0, 0, 0)
                )
                main_layer_draw.line(
                    ((padding, y_level - 5), (padding, y_level + 5)), (0, 0, 0)
                )
                draw_rotated_text(
                    main_layer,
                    -90,
                    (padding, y_level + 10),
                    reference_name + " at 0",
                    (0, 0, 0),
                )
                main_layer_draw.line(
                    (
                        (dimension[0] - padding, y_level - 5),
                        (dimension[0] - padding, y_level + 5),
                    ),
                    (0, 0, 0),
                )
                draw_rotated_text(
                    main_layer,
                    -90,
                    (dimension[0] - padding + 16, y_level + 10),
                    reference_name + " at " + str(len(heat_values)),
                    (0, 0, 0),
                )

                reads_pos = (16, dimension[1] - 48)
                reads_text = "Read coverage"
                reads_bb = main_layer_draw.textbbox(reads_pos, reads_text)
                main_layer_draw.text(reads_pos, reads_text, (0, 0, 0))
                main_layer_draw.rounded_rectangle(
                    [
                        (reads_bb[2] + 8, reads_bb[1]),
                        (reads_bb[2] + 8 + 8, reads_bb[1] + 8),
                    ],
                    4,
                    heat_color,
                )

                abs_pos = (16, dimension[1] - 24)
                abs_text = "Regions with at least one read"
                abs_bb = main_layer_draw.textbbox(abs_pos, abs_text)
                main_layer_draw.text(abs_pos, abs_text, (0, 0, 0))
                main_layer_draw.rounded_rectangle(
                    [(abs_bb[2] + 8, abs_bb[1]), (abs_bb[2] + 8 + 8, abs_bb[1] + 8)],
                    4,
                    existence_color,
                )

                x0, y0, x1, y1 = (
                    round(padding),
                    round(y_level - heat_thickness_pxl / 2),
                    round(dimension[0] - padding),
                    round(y_level + heat_thickness_pxl / 2),
                )

                with heat_layer.resize(
                    (x1 - x0, y1 - y0), Image.Resampling.NEAREST
                ) as resized_heat_layer:
                    main_layer.paste(resized_heat_layer, (x0, y0), resized_heat_layer)

                abs_thickness_pxl = round(heat_thickness_pxl * 0.1)
                with absolute_layer.resize(
                    (x1 - x0, abs_thickness_pxl), Image.Resampling.NEAREST
                ) as resized_abs_layer:
                    main_layer.paste(
                        resized_abs_layer,
                        (x0, y0 + heat_thickness_pxl + 8),
                        resized_abs_layer,
                    )

                main_layer.save(output_path)


def count_readless_ref(patient_bam_path: str, reference_name: str = None):
    reference_length = 0
    coverage_map = []
    hit_map = []
    with pysam.AlignmentFile(patient_bam_path, "rb") as bamfile:
        if not reference_name:
            reference_name = bamfile.references[0]
        reference_length = bamfile.get_reference_length(reference_name)
        coverage_map = [0] * reference_length
        hit_map = [0] * reference_length
        patient_reads = bamfile.fetch()
        for patient_read in patient_reads:
            for i in range(patient_read.reference_start, patient_read.reference_end):
                coverage_map[i] = coverage_map[i] + 1
                hit_map[i] = 1
    return hit_map, coverage_map, reference_length, reference_name


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Simple program to calculate the average number of unread bases for a large dataset."
    )
    parser.add_argument(
        "input_dir",
        metavar="I",
        type=str,
        help="The directory containing the .bam and .bai files to check and average.",
    )
    parser.add_argument(
        "graphic_path",
        metavar="O",
        type=str,
        help="Output path for graphic, if not provided, no graphic is generated.",
        nargs="?",
    )
    parser.add_argument(
        "--calc-average-readless",
        metavar="-E",
        type=bool,
        help="Calculates the average lack of coverage.",
        default=False
    )
    parser.add_argument(
        "--calc-readless-regions",
        metavar="-R",
        type=bool,
        help="Calculate regions without any reads.",
        default=False
    )
    args = parser.parse_args()
    (
        hit_maps,
        ref_len,
        uncovered_counts,
        coverage_counts,
        reference_name,
    ) = count_readless_ref_many(args.input_dir)
    if args.calc_average_readless:
        avg = calculate_average_readless_refs(uncovered_counts)
        print(
            "Average of {0} bases that were not read out of {1} ({2}%).".format(
                avg, ref_len, 100 * avg / ref_len
            )
        )
    if args.calc_readless_regions:
        readless_regions = calculate_continuous_uncovered_regions(hit_maps)
        print("The following are continuous readless regions:")
        print(readless_regions)

    if args.graphic_path:
        gen_heatmap(reference_name, coverage_counts, (640, 360), 0.2, args.graphic_path)
