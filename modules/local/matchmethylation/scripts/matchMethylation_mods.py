#!/usr/bin/env python3

"""
matchMethylation_mods.py

Convert base-modification information in SAM MM/ML tags into a sequence encoding
for downstream nPhase-style methylation phasing.

Encoding:
    methylated / modified cytosine   -> T
    unmethylated cytosine             -> C
    uncertain cytosine                -> N
    A/G/T and non-target bases         -> A
    GpC context cytosine               -> A  # preserved from original script logic

Supported tags:
    MM:Z / Mm:Z
    ML:B:C / Ml:B:C

Supported cytosine modifications:
    C+m  5mC
    C+h  5hmC

Adenine or other modification groups are parsed to preserve ML order but are
ignored during cytosine methylation encoding.
"""

import argparse
import re
import sys
from collections import defaultdict


def parse_args():
    parser = argparse.ArgumentParser(
        description="Match methylation calls from MM/ML tags and edit SAM SEQ field."
    )

    parser.add_argument(
        "--pathToSam",
        required=True,
        help="Path to input SAM file."
    )

    parser.add_argument(
        "--output",
        required=True,
        help="Path to output SAM file."
    )

    parser.add_argument(
        "--mod-threshold",
        type=int,
        default=180,
        help="ML threshold for high-confidence modified cytosine. Default: 180."
    )

    parser.add_argument(
        "--uncertain-threshold",
        type=int,
        default=180,
        help="ML threshold for uncertain cytosine. Default: 180. "
        "Setting uncertain-threshold to the same value are mod-threshold will set any C without any high modification confidence as unmodified.)"
    )

    parser.add_argument(
        "--unknown-missing",
        action="store_true",
        help=(
            "If set, cytosines not covered by explicit C+m/C+h calls in an MM group "
            "with '?' skip mode are encoded as N instead of C."
        )
    )

    parser.add_argument(
        "--smf",
        action="store_true",
        help=(
            "If set, cytosines in GCG context will not be further considered. "
            "Fr data from single-molecule footprinting protols where GCG cytosines are methylated in open chromatin."
        )
    )

    return parser.parse_args()


def get_sam_tag(fields, tag_name):
    """
    Extract a SAM optional tag by name.

    Example:
        get_sam_tag(fields, "MM")
        get_sam_tag(fields, "ML")

    Returns the tag value without TAG:TYPE: prefix, or None if absent.

    Examples:
        MM:Z:C+m,1,2;       -> C+m,1,2;
        ML:B:C,200,100      -> C,200,100
    """
    prefix = f"{tag_name}:"

    for field in fields[11:]:
        if field.startswith(prefix):
            parts = field.split(":", 2)
            if len(parts) == 3:
                return parts[2]

    return None


def get_mm_tag(fields):
    """
    Extract MM/Mm tag.

    Prefer modern uppercase MM, but fall back to older Mm.
    """
    return get_sam_tag(fields, "MM") or get_sam_tag(fields, "Mm")


def get_ml_tag(fields):
    """
    Extract ML/Ml tag and return numeric probabilities as integers.

    Supports:
        ML:B:C,204,89,26,130
        Ml:B:C,204,89,26,130
    """
    ml_value = get_sam_tag(fields, "ML") or get_sam_tag(fields, "Ml")

    if ml_value is None:
        return None

    # Empty ML tag, e.g. ML:B:C or Ml:B:C
    if ml_value == "C":
        return []
    
    if not ml_value.startswith("C,"):
        raise ValueError(f"Unsupported ML/Ml format: {ml_value}")

    values = ml_value.split(",", 1)[1]

    if values == "":
        return []

    return [int(x) for x in values.split(",")]


def reverse_complement(seq):
    """
    Reverse-complement a DNA sequence.
    """
    complement = str.maketrans("ACGTUNacgtun", "TGCAANtgcaan")
    return seq.translate(complement)[::-1]


def split_mod_codes(code_string):
    """
    Split the modification-code part of an MM group.

    Handles common one-letter codes:
        m, h, a

    Also keeps numeric ChEBI-style codes in parentheses as one code.

    Examples:
        "m"       -> ["m"]
        "h"       -> ["h"]
        "mh"      -> ["m", "h"]
        "(76792)" -> ["(76792)"]
    """
    codes = []
    i = 0

    while i < len(code_string):
        if code_string[i] == "(":
            j = code_string.find(")", i)
            if j == -1:
                raise ValueError(f"Malformed MM modification code: {code_string}")
            codes.append(code_string[i:j + 1])
            i = j + 1
        else:
            codes.append(code_string[i])
            i += 1

    return codes


def parse_mm_group_header(header):
    """
    Parse the left side of one MM group.

    Examples:
        C+m      -> canonical_base=C, strand=+, mod_codes=["m"], skip_mode=None
        C+h?     -> canonical_base=C, strand=+, mod_codes=["h"], skip_mode="?"
        C+mh?    -> canonical_base=C, strand=+, mod_codes=["m", "h"], skip_mode="?"
        C+m.     -> canonical_base=C, strand=+, mod_codes=["m"], skip_mode="."
    """
    match = re.match(r"^([A-Za-z])([+-])(.+?)([.?])?$", header)

    if match is None:
        raise ValueError(f"Could not parse MM group header: {header}")

    canonical_base = match.group(1).upper()
    strand = match.group(2)
    code_string = match.group(3)
    skip_mode = match.group(4)

    mod_codes = split_mod_codes(code_string)

    return canonical_base, strand, mod_codes, skip_mode


def canonical_base_positions(seq, canonical_base):
    """
    Return 0-based positions of the canonical base in the sequence.
    """
    canonical_base = canonical_base.upper()
    return [i for i, base in enumerate(seq) if base.upper() == canonical_base]


def expand_mm_deltas(seq, canonical_base, deltas):
    """
    Convert MM delta values into 0-based read positions.

    In MM tags, each number indicates how many canonical bases to skip before
    the next modified canonical base.
    """
    positions = canonical_base_positions(seq, canonical_base)

    expanded_positions = []
    base_index = -1

    for delta in deltas:
        base_index += delta + 1

        if base_index >= len(positions):
            raise ValueError(
                f"MM delta points beyond available {canonical_base} bases: "
                f"delta_index={base_index}, available={len(positions)}"
            )

        expanded_positions.append(positions[base_index])

    return expanded_positions


def parse_mm_ml_tags(seq, mm_tag, ml_values):
    """
    Parse MM/Mm and ML/Ml tags together.

    Returns:
        mod_probs:
            dict of read_position -> dict of (canonical_base, modification_code) -> ML probability

        skip_modes:
            list of parsed MM groups and their skip modes

    Example output:
        {
            25: {("C", "m"): 204, ("C", "h"): 26},
            81: {("C", "m"): 89,  ("C", "h"): 130},
            90: {("A", "a"): 220}
        }

    Important:
        ML values are consumed in the exact order of the MM groups.
        Non-cytosine modifications are parsed to keep ML alignment correct,
        but are ignored later during C methylation encoding.
    """
    mod_probs = defaultdict(dict)
    skip_modes = []

    if mm_tag is None:
        return {}, skip_modes

    if ml_values is None:
        ml_values = []

    ml_index = 0

    groups = [group for group in mm_tag.rstrip(";").split(";") if group]

    for group in groups:
        parts = group.split(",")

        if len(parts) < 1:
            continue

        header = parts[0]
        delta_strings = parts[1:]

        canonical_base, strand, mod_codes, skip_mode = parse_mm_group_header(header)

        deltas = [int(x) for x in delta_strings if x != ""]
        read_positions = expand_mm_deltas(seq, canonical_base, deltas)

        skip_modes.append(
            {
                "canonical_base": canonical_base,
                "strand": strand,
                "mod_codes": mod_codes,
                "skip_mode": skip_mode,
                "positions": read_positions,
            }
        )

        for pos in read_positions:
            for mod_code in mod_codes:
                if ml_index >= len(ml_values):
                    raise ValueError(
                        "Not enough ML values for MM tag. "
                        f"Needed more values while parsing group: {group}"
                    )

                mod_probs[pos][(canonical_base, mod_code)] = ml_values[ml_index]
                ml_index += 1

    if ml_index != len(ml_values):
        raise ValueError(
            "Unused ML values after parsing MM tag: "
            f"used={ml_index}, total={len(ml_values)}"
        )

    return dict(mod_probs), skip_modes


def parse_mm_ml_tags_for_sam_record(seq, flag, mm_tag, ml_values):
    """
    Parse MM/ML tags and return modification probabilities in the same
    coordinate system as the SAM SEQ field.

    For reverse-strand reads, MM tags are parsed in as-sequenced orientation,
    then positions are converted back to the SAM SEQ orientation.
    """
    is_reverse = bool(int(flag) & 16)

    seq_for_mm = reverse_complement(seq) if is_reverse else seq

    mod_probs, skip_modes = parse_mm_ml_tags(seq_for_mm, mm_tag, ml_values)

    if not is_reverse:
        return mod_probs, skip_modes

    read_len = len(seq)

    mod_probs_reoriented = {
        read_len - 2 - pos: probs
        for pos, probs in mod_probs.items()
    }

    for group in skip_modes:
        group["positions_as_sequenced"] = group["positions"]
        group["positions"] = [read_len - 2 - pos for pos in group["positions"]]

    return mod_probs_reoriented, skip_modes


def cytosine_unknown_due_to_question(pos, skip_modes):
    """
    Return True if a cytosine position falls under a C+m/C+h group with '?'
    skip mode but was not explicitly called in that group.

    This is conservative. It only evaluates C modification groups.
    """
    for group in skip_modes:
        if group["canonical_base"] != "C":
            continue

        if group["skip_mode"] != "?":
            continue

        if not any(code in {"m", "h"} for code in group["mod_codes"]):
            continue

        if pos not in group["positions"]:
            return True

    return False


def encode_sequence(
    seq,
    mod_probs,
    skip_modes,
    mod_threshold=180,
    uncertain_threshold=180,
    unknown_missing=False,
    smf=False
):
    """
    Encode the SAM SEQ field using cytosine modification probabilities.

    Preserves original script's encoding style:
        A/G/T -> A
        C in GpC context -> A
        high-confidence C+m or C+h -> T
        uncertain C+m or C+h -> N
        otherwise -> C
    """
    original_seq = list(seq)
    encoded_seq = list(seq)

    for n, base in enumerate(original_seq):
        base_upper = base.upper()

        if base_upper in {"A", "G", "T"}:
            encoded_seq[n] = "A"
            continue

        if base_upper != "C":
            encoded_seq[n] = "N"
            continue

        # For Single Molecule Footprinting Data
        # cytosine preceded by G is collapsed to A.
        # Note: this is "previous base is G" in SAM SEQ orientation.
        if n > 0 and original_seq[n - 1].upper() == "G" and smf:
            encoded_seq[n] = "A"
            continue

        c_mod_probs = mod_probs.get(n, {})

        scores = [
            c_mod_probs.get(("C", "m")),
            c_mod_probs.get(("C", "h")),
        ]
        scores = [score for score in scores if score is not None]

        if scores and max(scores) >= mod_threshold:
            encoded_seq[n] = "T"
        elif scores and max(scores) >= uncertain_threshold:
            encoded_seq[n] = "N"
        elif unknown_missing and cytosine_unknown_due_to_question(n, skip_modes):
            encoded_seq[n] = "N"
        else:
            encoded_seq[n] = "C"

    return "".join(encoded_seq)


def process_sam(
    input_sam,
    output_sam,
    mod_threshold=180,
    uncertain_threshold=180,
    unknown_missing=False,
    smf=False
):
    read_number = 0
    filter_number = 0
    no_mod_tag_number = 0
    parse_error_number = 0

    total_read_length = 0
    max_read_length = 0

    first_bp = float("inf")
    last_bp = 0

    with open(input_sam, "r") as samfile, open(output_sam, "w") as samout:
        for line_number, line in enumerate(samfile, start=1):
            if not line.strip():
                continue

            fields = line.rstrip("\n").split("\t")

            # Header lines
            if fields[0].startswith("@"):
                samout.write(line)
                continue

            if len(fields) < 11:
                filter_number += 1
                continue

            if fields[9] == "*":
                filter_number += 1
                continue

            read_number += 1

            flag = fields[1]
            pos = int(fields[3])
            seq = fields[9]

            read_len = len(seq)
            total_read_length += read_len
            max_read_length = max(max_read_length, read_len)

            first_bp = min(first_bp, pos)
            last_bp = max(last_bp, pos + read_len)

            mm_tag = get_mm_tag(fields)
            ml_values = get_ml_tag(fields)

            if mm_tag is None or ml_values is None:
                no_mod_tag_number += 1
                mod_probs = {}
                skip_modes = []
            else:
                try:
                    mod_probs, skip_modes = parse_mm_ml_tags_for_sam_record(
                        seq=seq,
                        flag=flag,
                        mm_tag=mm_tag,
                        ml_values=ml_values,
                    )
                except Exception as exc:
                    parse_error_number += 1
                    print(
                        f"Warning: could not parse MM/ML tags at SAM line {line_number}: {exc}",
                        file=sys.stderr,
                    )
                    mod_probs = {}
                    skip_modes = []

            encoded_seq = encode_sequence(
                seq=seq,
                mod_probs=mod_probs,
                skip_modes=skip_modes,
                mod_threshold=mod_threshold,
                uncertain_threshold=uncertain_threshold,
                unknown_missing=unknown_missing,
                smf=smf,
            )

            fields[9] = encoded_seq
            samout.write("\t".join(fields) + "\n")

    print(f"{read_number} reads were edited")
    print(f"{filter_number} reads were filtered out")
    print(f"{no_mod_tag_number} reads had no MM/ML or Mm/Ml tags")
    print(f"{parse_error_number} reads had MM/ML parsing errors")

    if read_number > 0 and first_bp != float("inf") and last_bp > first_bp:
        region_length = int(last_bp) - int(first_bp)
        average_read_length = total_read_length / read_number
        coverage = total_read_length / region_length

        print("Length of region:", region_length)
        print("Average read length:", average_read_length)
        print("Average coverage of", coverage, "X")
        print("Maximum read Length:", max_read_length)
    else:
        print("Length of region: NA")
        print("Average read length: NA")
        print("Average coverage of NA X")
        print("Maximum read Length:", max_read_length)


def main():
    args = parse_args()

    print("Matching...")

    process_sam(
        input_sam=args.pathToSam,
        output_sam=args.output,
        mod_threshold=args.mod_threshold,
        uncertain_threshold=args.uncertain_threshold,
        unknown_missing=args.unknown_missing,
        smf=args.smf,
    )


if __name__ == "__main__":
    main()
