import argparse
from ast import Str
from distutils.log import error
import json
import os
from typing import List
from PIL import Image, ImageDraw
import pyensembl
from Bio import Entrez
import requests
import pysam

DIM = (1280, 720)
NUM_LINE_PADDING = 0.1
BG = (255, 255, 255, 255)


def draw_seq_line(padding, y_pos, ws_image: Image.Image, title="", title_y_shift=0, l_end_height=4, line_thickness=2, l_end_size=2, line_color=(0, 0, 0, 255)):
    with Image.new("RGBA", DIM, (255, 255, 255, 0)) as line_layer:
        draw = ImageDraw.Draw(line_layer)

        draw.line([
            (padding, y_pos),
            (DIM[0] - padding, y_pos)
        ], line_color, line_thickness)

        draw.line(
            [
                (padding, y_pos - l_end_height),
                (padding, y_pos + l_end_height + line_thickness)
            ], line_color, l_end_size
        )
        draw.line(
            [
                (DIM[0] - side_padding, y_pos - l_end_height),
                (DIM[0] - side_padding, y_pos + l_end_height + line_thickness)
            ], line_color, l_end_size
        )
        draw.text((padding + 2, y_pos - l_end_height -
                  line_thickness - 4 + title_y_shift), title, line_color)

        ws_image.alpha_composite(line_layer)


def download_ensembl_data(release_num=107) -> pyensembl.EnsemblRelease:
    print("Downloading Ensembl release number {0} for the human genome...".format(
        release_num))
    data = pyensembl.EnsemblRelease(
        release_num, species=pyensembl.species.human)
    data.download()
    data.index()
    print("Done downloading Ensembl release number {0} for the human genome...".format(
        release_num))
    return data


def chrom_line_ends_annotate(ws_image: Image.Image, summary_dict: dict, padding: float, y_pos: float, l_end_height=4, text_color=(0, 0, 0, 255)):
    gene_start, gene_end = summary_dict["gene_position"].split("-")
    if gene_start.startswith("c"):
        gene_start, gene_end = gene_end, gene_start
        gene_end = int(gene_end[1:]) + 1
        gene_start = int(gene_start)
    else:
        gene_start = int(gene_start) + 1
        gene_end = int(gene_end)
    annotate_line_ends(ws_image, "Chr{0}:{1}".format(summary_dict["chromosome"], gene_start), "Chr{0}:{1}".format(
        summary_dict["chromosome"], gene_end), padding, y_pos, l_end_height, text_color)


def annotate_line_ends(ws_image: Image.Image, start: str, end: str, padding, y_pos, l_end_height=4, text_color=(0, 0, 0, 255)):
    line_length = DIM[0] - (2*padding)

    chrom_label_text_size_space = 4
    draw_rotated_text(ws_image, 270, (padding, y_pos + l_end_height + chrom_label_text_size_space),
                      start, text_color)
    draw_rotated_text(ws_image, 270, (padding + 10 + 5 + line_length, y_pos + l_end_height + chrom_label_text_size_space),
                      end, text_color)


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
    print("Using gene on chromosome {0} starting at {1} ending at {2}.".format(
        summary_dict["chromosome"], gene_start, gene_end))
    genes = hg.genes_at_locus(
        contig=summary_dict["chromosome"], position=gene_start, end=gene_end)
    if len(genes) > 1:
        print("Found more than one gene at similar positions. Selecting first one...")
    return genes[0]


def annotate_with_exon_line(ws_image: Image.Image, summary_dict: dict, padding, y_pos, gene, box_thickness=16, fill=(0, 200, 255, 150)):
    line_length = DIM[0] - (2*padding)
    print("Annotating with exons on line at y level {0}.".format(y_pos))
    exon_i = 0
    print("Found gene {0} at {1} on Chr{2}.".format(
        gene, gene.start, summary_dict["chromosome"]))
    for exon in gene.exons:
        print("Annotating exon {0}.".format(exon.id))
        with Image.new("RGBA", DIM, (255, 255, 255, 0)) as exon_layer:
            exon_draw = ImageDraw.Draw(exon_layer)
            exon_rel_start = (
                exon.start - gene.start) / (gene.end - gene.start)
            exon_rel_end = (exon.end - gene.start) / \
                (gene.end - gene.start)
            exon_draw.rounded_rectangle([((exon_rel_start * line_length) + padding, y_pos - box_thickness//2),
                                         (exon_rel_end * line_length + padding, y_pos + box_thickness//2)], 8, fill=fill)
            ws_image.alpha_composite(exon_layer)
        exon_i += 1
    print(
        "Completed annotating line at y level {0} with exons from Ensembl.".format(y_pos))


def annotate_with_prot_feat_line(ws_image: Image.Image, padding, y_pos, email, gene, features: List[str], note_desc=True, box_thickness=32, y_shift=0, text_y_shift=0, feat_type_colors={}, allow_dots=True, dot_radius=6):
    feature_type_colors = {
        "Signal": (102, 255, 178, 200),
        "Domain": (255, 0, 255, 200),
        "Motif": (255, 0, 102, 200),
        "Glycosylation": (100, 153, 51, 200),
        "Disulfide bond": (255, 255, 0, 200),
        "Cross-link": (102, 153, 153, 200),
        "Natural variant": (128, 0, 0, 200),
        "Chain": (255, 0, 0, 200),
        "Topological domain": (0, 106, 195, 200),
        "Transmembrane": (0, 26, 58, 200),
        "Repeat": (72, 245, 39, 200),
        "Modified residue": (255, 0, 0, 200),
        "Alternative sequence": (255, 0, 0, 200),
        "Mutagenesis": (255, 0, 0, 200),
        "Sequence conflict": (255, 0, 0, 200),
        "Beta strand": (255, 0, 102, 200),
        "Helix": (229, 200, 57, 200),
        "Turn": (110, 64, 25, 200)
    }
    for feature in feat_type_colors.keys():
        feature_type_colors[feature] = feat_type_colors[feature]

    print("Annotating line at y level {0} with protein features {1}...".format(
        y_pos, features))

    line_length = DIM[0] - (2*padding)

    features_found = set()

    Entrez.email = email
    with Entrez.esearch(db="protein", retmax=10, term=gene.id) as search_handle:
        search_record = Entrez.read(search_handle)
        if int(search_record["Count"]) > 1:
            error(
                "More than 1 protein found with id \"{0}\". Aborting.".format(gene.id))
            exit(gene)
        with Entrez.esummary(db="protein", id=search_record["IdList"][0]) as protein_summary_handle:
            protein_record = Entrez.read(protein_summary_handle)
            uniprot_id = protein_record[0]["AccessionVersion"].split(".")[0]
            print("Using UniProt ID {0}.".format(uniprot_id))
            protein_data = requests.get(
                "https://rest.uniprot.org/uniprotkb/{0}".format(uniprot_id)).json()
            protein_length = protein_data["sequence"]["length"]
            for feature in protein_data["features"]:
                if not feature["type"] in features:
                    continue
                else:
                    features_found.add(feature["type"])
                print("Highlighting {0} from {1} to {2} with color {3}.".format(
                    feature["type"], feature["location"]["start"]["value"], feature["location"]["end"]["value"], feature_type_colors[feature["type"]]))
                rel_start = feature["location"]["start"]["value"] / \
                    protein_length
                rel_end = feature["location"]["end"]["value"] / protein_length
                with Image.new("RGBA", DIM, (255, 255, 255, 0)) as feature_layer:
                    feature_drawn = ImageDraw.Draw(feature_layer)
                    if allow_dots and feature["location"]["start"]["value"] == feature["location"]["end"]["value"]:
                        feature_drawn.ellipse([((rel_start * line_length + padding) - dot_radius, y_pos - dot_radius), (
                            (rel_start * line_length + padding) + dot_radius, y_pos + dot_radius)], feature_type_colors[feature["type"]])
                    else:
                        feature_drawn.rounded_rectangle([((rel_start * line_length) + padding, y_pos - box_thickness//2 + y_shift), (
                            rel_end * line_length + padding, y_pos + box_thickness//2 + y_shift)], 8, fill=feature_type_colors[feature["type"]])

                    if note_desc:
                        angle = 270
                        additional_y_shift = 0
                        if y_shift > 0:
                            additional_y_shift = y_shift
                        note = feature["description"]
                        if len(note) == 0:
                            note = feature["type"]
                        draw_rotated_text(feature_layer, angle, (rel_start * line_length +
                                          padding + 8, y_pos + box_thickness // 2 + 6 + text_y_shift + additional_y_shift), note, (0, 0, 0, 255))

                    ws_image.alpha_composite(feature_layer)
    print("Completed annotating line at y level {0} with protein features {1}.".format(
        y_pos, features))
    return features_found, feature_type_colors


def annotate_with_rsid_line(ws_image: Image.Image, padding: float, y_pos: float, summary_dict: dict, whitelist=None, dot_color=(0, 0, 0, 255), point_radius=4, name=True):
    print(
        "Annotating line at y level {0} with locations of SNPs.".format(y_pos))
    line_length = DIM[0] - (2*padding)

    gene_start, gene_end = summary_dict["gene_position"].split("-")
    if gene_start.startswith("c"):
        gene_start, gene_end = gene_end, gene_start
        gene_end = int(gene_end[1:]) + 1
        gene_start = int(gene_start)
    else:
        gene_start = int(gene_start) + 1
        gene_end = int(gene_end)

    for rsid in summary_dict["snps"].keys():
        if whitelist and not rsid in whitelist:
            print("rs{0} was skipped due to whitelist.".format(rsid))
            continue
        print("Annotating rs{0} position.".format(rsid))
        with Image.new("RGBA", DIM, (255, 255, 255, 0)) as rsid_layer:
            rsid_draw = ImageDraw.Draw(rsid_layer)
            rsid = rsid.strip()
            rel_pos = (summary_dict["snps"][rsid]
                       ["location"] - gene_start) / (gene_end - gene_start)
            snp_x_pos = rel_pos * line_length + padding
            rsid_draw.ellipse([(snp_x_pos - point_radius, y_pos - point_radius),
                               (snp_x_pos + point_radius, y_pos + point_radius)], dot_color)
            if name:
                draw_rotated_text(rsid_layer, -90, (snp_x_pos + point_radius,
                                  y_pos + point_radius + 4), "rs" + rsid, (0, 0, 0, 180))
            ws_image.alpha_composite(rsid_layer)
    print(
        "Completed annotating line at y level {0} with locations of SNPs.".format(y_pos))


def annotate_with_tl_rsid_line(ws_image: Image.Image, padding: float, y_pos: float, email, summary_dict: dict, gene, whitelist=None, dot_color=(0, 0, 0, 255), point_radius=4, text_annotation=True, text_y_shift=0):
    print(
        "Annotating line at y level {0} with SNPs post translation.".format(y_pos))
    line_length = DIM[0] - (2*padding)

    print(
        "From Ensembl human genome, detected gene to be {0}.".format(gene.gene_name))

    Entrez.email = email
    with Entrez.esearch(db="protein", retmax=10, term=gene.id) as search_handle:
        search_record = Entrez.read(search_handle)
        if int(search_record["Count"]) > 1:
            error(
                "More than 1 protein found with id \"{0}\". Aborting.".format(gene.id))
            exit(gene)
        with Entrez.esummary(db="protein", id=search_record["IdList"][0]) as protein_summary_handle:
            protein_record = Entrez.read(protein_summary_handle)
            uniprot_id = protein_record[0]["AccessionVersion"].split(".")[0]
            protein_data = requests.get(
                "https://rest.uniprot.org/uniprotkb/{0}".format(uniprot_id)).json()

            protein_length = protein_data["sequence"]["length"]

            print("Looking for the Ensembl transcript ID of the uniprot database...")
            ensembl_transcript_id = None
            for reference in protein_data["uniProtKBCrossReferences"]:
                if reference["database"] != "MANE-Select":
                    continue
                print("Found Ensembl transcript ID {0} under the Mane-select database. Assuming to be the one used in uniprot and continuing...".format(
                    reference["id"]))
                ensembl_transcript_id = reference["id"].split(".")[0]
                break
            if not ensembl_transcript_id:
                error("Could not find Ensembl transcript ID from UniProt. Aborting.")
                exit(protein_data)

            print("Entrez determines length of the {0} protein to be {1}.".format(
                gene.gene_name, protein_length))

            for rsid in summary_dict["snps"].keys():
                if whitelist and not rsid in whitelist:
                    print(
                        "Skipping {0} due to not being a whitelisted SNP.".format(rsid))
                    continue
                rsid_sum_consequences = summary_dict["snps"][rsid]["consequences"].split(
                    ", ")
                if not ("missense_variant" in rsid_sum_consequences or "synonymous_variant" in rsid_sum_consequences):
                    print(
                        "Skipping {0} due to not being a missense or synonymous variant.".format(rsid))
                    continue
                print("Attempting to annotate with SNP rs{0}.".format(rsid))
                ensembl_csq = "https://rest.ensembl.org/vep/human/id/rs{0}?content-type=application/json".format(
                    rsid)
                ensembl_csq = requests.get(ensembl_csq).json()[0]
                added_variants = {}
                if ensembl_csq["most_severe_consequence"] != "missense_variant" and ensembl_csq["most_severe_consequence"] != "synonymous_variant":
                    print(
                        "NOTICE: rs{0} is either missense or synonymous but ensembl represents as neither. Skipping...".format(rsid))
                    continue
                for csq in ensembl_csq["transcript_consequences"]:
                    if ensembl_transcript_id != csq["transcript_id"]:
                        print("Skipping consequence due to unmatched Ensembl transcript ID (looking for {0}, not {1}).".format(
                            ensembl_transcript_id, csq["transcript_id"]))
                        continue
                    if not ("missense_variant" in csq["consequence_terms"] or "synonymous_variant" in csq["consequence_terms"]):
                        print(
                            "Skipping consequence as it is not a missense or synonymous variant.")
                        continue
                    if csq["protein_start"] != csq["protein_end"]:
                        error(
                            "The start and end values of the retrieved SNP post translation is not the same. Aborting.")
                        exit(csq)
                    csq_pos = csq["protein_start"]
                    if not csq["variant_allele"] in summary_dict["snps"][rsid]["alleles"]:
                        print("Skipping {0} at {1} as the alternate allele causing this consequence does not exist in the summary.".format(
                            csq["codons"], csq_pos))
                        continue
                    print("Annotating consequence {0} at {1}.".format(
                        csq["codons"], csq_pos))

                    with Image.new("RGBA", DIM, (255, 255, 255, 0)) as rsid_layer:
                        rsid_draw = ImageDraw.Draw(rsid_layer)
                        rsid = rsid.strip()
                        rel_pos = csq_pos / protein_length
                        snp_x_pos = rel_pos * line_length + padding
                        rsid_draw.ellipse([(snp_x_pos - point_radius, y_pos - point_radius),
                                           (snp_x_pos + point_radius, y_pos + point_radius)], dot_color)
                        if text_annotation:
                            draw_rotated_text(rsid_layer, -90, (snp_x_pos + 4, y_pos +
                                              point_radius + 4 + text_y_shift), csq["amino_acids"] + " - rs" + rsid, (0, 0, 0, 180))
                        ws_image.alpha_composite(rsid_layer)
                    if (not csq_pos in added_variants):
                        added_variants[csq_pos] = csq["variant_allele"]
    print(
        "completed annotating line at y level {0} with SNPs post translation.".format(y_pos))


def draw_rotated_text(image, angle, xy, text, fill, *args, **kwargs):
    """ From: https://stackoverflow.com/a/45405131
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
    mask = Image.new('L', mask_size, 0)

    # add text to mask
    draw = ImageDraw.Draw(mask)
    draw.text((max_dim, max_dim), text, 255, *args, **kwargs)

    if angle % 90 == 0:
        # rotate by multiple of 90 deg is easier
        rotated_mask = mask.rotate(angle)
    else:
        # rotate an an enlarged mask to minimize jaggies
        bigger_mask = mask.resize((max_dim*8, max_dim*8),
                                  resample=Image.BICUBIC)
        rotated_mask = bigger_mask.rotate(angle).resize(
            mask_size, resample=Image.LANCZOS)

    # crop the mask to match image
    mask_xy = (max_dim - xy[0], max_dim - xy[1])
    b_box = mask_xy + (mask_xy[0] + width, mask_xy[1] + height)
    mask = rotated_mask.crop(b_box)

    # paste the appropriate color, with the text transparency mask
    color_image = Image.new('RGBA', image.size, fill)
    image.paste(color_image, mask)


def generate_color_legend(ws_image: Image.Image, ws_dim: tuple[int, int], pos: tuple[int, int], legend: dict):
    print("Generating legend at {0}...".format(pos))
    box_width = 8
    box_height = 8
    distance_between_hor = 8
    distance_between_vert = 4
    current_x, current_y = pos

    first_after = False
    col_width = 0
    for key in legend.keys():
        with Image.new("RGBA", DIM, (255, 255, 255, 0)) as key_layer:
            key_draw = ImageDraw.Draw(key_layer)
            x0, y0, x1, y1 = key_draw.textbbox((current_x, current_y), key)
            text_width = x1 - x0
            key_width = text_width + box_width + distance_between_hor
            text_height = y1 - y0
            key_height = max(text_height + distance_between_vert,
                             box_height + distance_between_vert)
            if first_after:
                if current_y + key_height > ws_dim[1]:
                    current_y = pos[1]
                    current_x = current_x + col_width + distance_between_hor
                    x0, y0, x1, y1 = key_draw.textbbox(
                        (current_x, current_y), key)
                    text_width = x1 - x0
                    key_width = text_width + box_width + \
                        (distance_between_hor)
                    text_height = y1 - y0
                    key_height = max(text_height + distance_between_vert,
                                     box_height + distance_between_vert)
                    if current_x + key_width > ws_dim[0]:
                        error("Not enough space for legend. Aborting.")
                        exit(ws_image)

            if key_width > col_width:
                col_width = key_width

            key_draw.text((current_x, current_y), key, (0, 0, 0, 255))
            key_draw.rounded_rectangle(
                [(x1 + distance_between_hor, y0), (x1 + distance_between_hor + box_width, y0 + box_height)], 4, legend[key])
            current_y = current_y + key_height

            first_after = True
            ws_image.alpha_composite(key_layer)
    print("Completed generating legend at {0}.".format(pos))


def save_image(ws_image: Image, path: str):
    print("Saving image to {0}...".format(path))
    ws_image.save(path, "PNG")
    print("Complete.")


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


def render_heatmap(ws_image: Image.Image, y_level: int, coverage_maps: dict, bar_thickness: float, hit_y_shift=0, heat_color_multiplier=1, heat_color: tuple[int, int, int] = (255, 10, 20, 255), existence_color: tuple[int, int, int] = (50, 255, 50, 200)):
    heat_values = None
    max_depth = 0
    for coverage_flags in coverage_maps.values():
        if heat_values is None:
            heat_values = [0] * len(coverage_flags)
        for i in range(len(heat_values)):
            heat_values[i] = heat_values[i] + coverage_flags[i]
            if (heat_values[i] > max_depth):
                max_depth = heat_values[i]
    for i in range(len(heat_values)):
        heat_values[i] = (min(heat_values[i] * heat_color_multiplier,
                          max_depth) / max_depth) * heat_color[3]
    with Image.new("RGBA", (len(heat_values), 1), (255, 255, 255, 0)) as heat_layer:
        draw_heat_layer = ImageDraw.Draw(heat_layer)
        for heat_val_ind in range(len(heat_values)):
            heat_val = heat_values[heat_val_ind]
            draw_heat_layer.point(
                (heat_val_ind, 0), (heat_color[0], heat_color[1], heat_color[2], round(heat_val)))
        with Image.new("RGBA", (len(heat_values), 1), (255, 255, 255, 0)) as absolute_layer:
            draw_abs_layer = ImageDraw.Draw(absolute_layer)
            for heat_val_ind in range(len(heat_values)):
                abs_val = 255 if heat_values[heat_val_ind] > 0 else 0
                draw_abs_layer.point(
                    (heat_val_ind, 0), (existence_color[0], existence_color[1], existence_color[2], abs_val))
            with Image.new("RGBA", DIM, (255, 255, 255, 0)) as main_layer:
                padding = (0.1 * DIM[0]) / 2
                heat_thickness_pxl = bar_thickness

                x0, y0, x1, y1 = (round(padding), round(y_level - heat_thickness_pxl / 2), round(
                    DIM[0] - padding), round(y_level + heat_thickness_pxl / 2))

                with heat_layer.resize((x1-x0, y1-y0), Image.Resampling.NEAREST) as resized_heat_layer:
                    main_layer.paste(resized_heat_layer,
                                     (x0, y0), resized_heat_layer)

                abs_thickness_pxl = max(round(heat_thickness_pxl * 0.1), 1)
                with absolute_layer.resize((x1-x0, abs_thickness_pxl), Image.Resampling.NEAREST) as resized_abs_layer:
                    main_layer.paste(
                        resized_abs_layer, (x0, y0 + heat_thickness_pxl + 8 + hit_y_shift), resized_abs_layer)

                ws_image.alpha_composite(main_layer)
    return {
        "Overall coverage": heat_color,
        "Has coverage": existence_color
    }


def count_readless_ref_many(bam_directory: str, reference_name: str = None):
    hit_maps = {}
    coverage_maps = {}
    uncovered_counts = {}
    reference_length = 0
    for item in os.listdir(bam_directory):
        item_path = os.path.join(bam_directory, item)
        if not (os.path.isfile(item_path) and os.path.splitext(item)[1] == ".bam"):
            continue
        hit_maps[item_path], coverage_maps[item_path], reference_length, reference_name = count_readless_ref(
            item_path, reference_name)
        uncovered_counts[item_path] = reference_length - \
            sum(hit_maps[item_path])
    return hit_maps, reference_length, uncovered_counts, coverage_maps, reference_name


def calculate_average_readless_refs(readless_ref_data: dict):
    total_readless_refs = 0
    for bam_file_path in readless_ref_data.keys():
        total_readless_refs += readless_ref_data[bam_file_path]
    return total_readless_refs / len(readless_ref_data)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Generate graphic for set of SNPs.")
    parser.add_argument("email", metavar="m", type=str, nargs=1,
                        help="Email for accessing NCBI Entrez system.")
    parser.add_argument("summary_dict_path", metavar="d", type=str,
                        nargs=1, help="Path to summary dictionary to use.")
    parser.add_argument("output_path", metavar="o", type=str,
                        nargs=1, help="Path to output file.")
    parser.add_argument("significant_path", metavar="s", nargs="?",
                        help="The path to the text file containing rsIDs of significant SNPs per each row.")
    parser.add_argument("alignment_dir", metavar="a", type=str, nargs="?",
                        help="Directory containing .bam alignment files for this gene. Used to generate heatmap of coverage.")
    args = parser.parse_args()

    summary_dict = {}
    with open(args.summary_dict_path[0]) as summary_dict_path:
        summary_dict = json.load(summary_dict_path)

    hg38 = download_ensembl_data()
    gene = fetch_gene_from_ensembl(summary_dict, hg38)

    if args.alignment_dir:
        hit_maps, reference_length, uncovered_counts, coverage_maps, reference_name = count_readless_ref_many(
            args.alignment_dir)

    with Image.new("RGBA", DIM, BG) as current_work:
        side_padding = (NUM_LINE_PADDING * DIM[0]) // 2
        significant_rsids = []
        if (args.significant_path):
            with open(args.significant_path, "r") as sig_file:
                for sig_rsid in sig_file:
                    significant_rsids.append(
                        sig_rsid.strip().replace("\n", ""))
        else:
            significant_rsids = None
        heatmap_gene_line_y = DIM[1] * (0.09)
        draw_seq_line(side_padding, heatmap_gene_line_y, current_work,
                      title="All SNP positions (heatmap)", title_y_shift=-10)
        if args.alignment_dir:
            heatmap_legend = render_heatmap(
                current_work, heatmap_gene_line_y + 8, coverage_maps, 16, -8, 1.8, heat_color=(255, 98, 0, 255), existence_color=(0, 0, 255, 200))
        chrom_line_ends_annotate(
            current_work, summary_dict, side_padding, heatmap_gene_line_y)
        annotate_with_exon_line(
            current_work, summary_dict, side_padding, heatmap_gene_line_y, gene)
        # TODO: Annotate regions (promoters, terminator, etc.)
        annotate_with_rsid_line(current_work, side_padding, heatmap_gene_line_y, summary_dict, dot_color=(
            150, 0, 0, 80), point_radius=6, name=False)

        significant_line_y = DIM[1] * (0.26)
        draw_seq_line(
            side_padding, significant_line_y, current_work, title="Significant SNPs", title_y_shift=-10)
        annotate_with_exon_line(
            current_work, summary_dict, side_padding, significant_line_y, gene)
        annotate_with_rsid_line(
            current_work, side_padding, significant_line_y, summary_dict, whitelist=significant_rsids)

        ptm_domains_y = DIM[1] * 0.40
        draw_seq_line(
            side_padding, ptm_domains_y, current_work, title="Post translational modification regions, repeats and domains", title_y_shift=-18)
        features_found, used_feature_colors = annotate_with_prot_feat_line(current_work, side_padding, ptm_domains_y, args.email[0], gene, [
                                                                           "Signal", "Glycosylation", "Disulfide bond", "Cross-link"], False)
        features_found.update(
            annotate_with_prot_feat_line(
                current_work, side_padding, ptm_domains_y, args.email[0], gene, ["Domain"], y_shift=12)[0],
            annotate_with_prot_feat_line(
                current_work, side_padding, ptm_domains_y, args.email[0], gene, ["Motif"], y_shift=20)[0],
            annotate_with_prot_feat_line(
                current_work, side_padding, ptm_domains_y, args.email[0], gene, ["Repeat"], y_shift=18)[0]
        )
        annotate_with_tl_rsid_line(
            current_work, side_padding, ptm_domains_y, args.email[0], summary_dict, gene, text_y_shift=12, whitelist=significant_rsids)

        secondary_structure_y = DIM[1] * 0.6
        draw_seq_line(side_padding, secondary_structure_y, current_work,
                      title="Secondary structure", title_y_shift=-18)
        features_found.update(annotate_with_prot_feat_line(current_work, side_padding, secondary_structure_y,
                              args.email[0], gene, ["Beta strand", "Turn", "Helix"], note_desc=False)[0])
        annotate_with_tl_rsid_line(current_work, side_padding, secondary_structure_y,
                                   args.email[0], summary_dict, gene, point_radius=2, text_y_shift=12, whitelist=significant_rsids)

        subcellular_location_y = DIM[1] * 0.79
        draw_seq_line(side_padding, subcellular_location_y, current_work,
                      title="Subcellular location", title_y_shift=-18)
        features_found.update(annotate_with_prot_feat_line(current_work, side_padding, subcellular_location_y,
                              args.email[0], gene, ["Topological domain", "Transmembrane"], text_y_shift=18)[0])
        annotate_with_tl_rsid_line(current_work, side_padding, subcellular_location_y,
                                   args.email[0], summary_dict, gene, point_radius=2, text_y_shift=16, whitelist=significant_rsids)

        legend = {
            "Exonic region": (0, 200, 255, 150)
        }
        for feature in features_found:
            legend[feature] = used_feature_colors[feature]
        for heatmap_leg_key in heatmap_legend.keys():
            legend[heatmap_leg_key] = heatmap_legend[heatmap_leg_key]

        generate_color_legend(current_work, DIM, (15, DIM[1] * 0.95), legend)

        save_image(current_work, args.output_path[0])
        current_work.close()
