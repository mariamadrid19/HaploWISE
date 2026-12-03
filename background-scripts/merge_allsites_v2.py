#!/usr/bin/env python3

import argparse
import os
import sys
import pysam


def parse_args():
    p = argparse.ArgumentParser(
        description=(
            "Combine phased SNPs with DP-filtered invariant "
            "sites from a bcftools all-sites VCF."
        )
    )
    p.add_argument("--allsites", required=True)
    p.add_argument("--beagle", required=True)
    p.add_argument("--phased", required=True)
    p.add_argument("--imputed", required=True)
    p.add_argument("--noimpute", required=True)
    p.add_argument("--min-dp", type=int, default=10)
    return p.parse_args()


def next_or_none(iterator):
    return next(iterator, None)


def record_key(rec):
    return (
        rec.contig,
        rec.pos,
        rec.ref,
        tuple(rec.alts or ())
    )


def check_snp(rec):
    if len(rec.ref) != 1 or rec.ref not in "ACGT":
        raise ValueError(f"Not a SNP: {record_key(rec)}")

    if not rec.alts or any(
        len(a) != 1 or a not in "ACGT"
        for a in rec.alts
    ):
        raise ValueError(f"Not a SNP: {record_key(rec)}")


def write_phased_snp(source, output, samples):
    # Copy the phased SNP genotype, but not stale
    # INFO/FORMAT annotations from imputation.
    rec = output.new_record(
        contig=source.contig,
        start=source.start,
        stop=source.stop,
        alleles=source.alleles
    )

    for name in samples:
        gt = source.samples[name].get("GT")

        if gt is None:
            gt = (None, None)

        rec.samples[name]["GT"] = tuple(gt)

        if all(a is not None for a in gt):
            rec.samples[name].phased = (
                source.samples[name].phased
            )

    output.write(rec)


def is_reference_only(rec):
    """
    Identify records containing only reference or missing alleles.

    Candidate SNP ALT alleles are allowed, provided no individual
    has a called alternate allele.

    Indels, symbolic alleles and ambiguous bases are excluded.
    """

    bases = {"A", "C", "G", "T"}

    if rec.ref not in bases:
        return False

    if rec.alts is not None:
        if any(alt not in bases for alt in rec.alts):
            return False

    for sample in rec.samples.values():

        gt = sample.get("GT")

        if gt is None:
            continue

        if any(a is not None and a != 0 for a in gt):
            return False

    return True


def write_invariant(
    source, out_imp, out_noimp, samples, min_dp
):
    """
    Write a reference-only position to both output VCFs.

    Preserve reference genotypes when DP >= min_dp.
    Otherwise, mask the genotype as missing.

    Reconstruct the record with ALT=. and GT:DP only,
    avoiding stale allele-dependent annotations.
    """

    genotypes = {}
    depths = {}

    n_callable = 0

    for name in samples:

        src = source.samples[name]

        gt = src.get("GT")
        dp = src.get("DP")

        depths[name] = dp

        if (
            gt is not None
            and tuple(gt) == (0, 0)
            and dp is not None
            and dp >= min_dp
        ):
            genotypes[name] = (0, 0)
            n_callable += 1

        else:
            genotypes[name] = (None, None)

    # For newly recovered candidate-ALT positions,
    # require at least one callable reference genotype.
    #
    # Preserve the original behaviour for ALT=. records.

    if source.alts is not None and n_callable == 0:
        return False

    for output in (out_imp, out_noimp):

        if source.alts is None:
            rec = source.copy()

            # Remove INFO annotations that may no longer
            # describe the masked genotypes.
            rec.info.clear()

        else:
            rec = output.new_record(
                contig=source.contig,
                start=source.start,
                stop=source.start + 1,
                alleles=(source.ref, ".")
            )

        for name in samples:

            rec.samples[name]["GT"] = genotypes[name]
            rec.samples[name]["DP"] = depths[name]
            rec.samples[name].phased = False

        output.write(rec)

    return True

def main():
    args = parse_args()

    inputs = [
        args.allsites,
        args.beagle,
        args.phased
    ]

    for path in inputs:
        if not os.path.isfile(path):
            raise FileNotFoundError(path)

    allsites = pysam.VariantFile(args.allsites)
    beagle = pysam.VariantFile(args.beagle)
    phased = pysam.VariantFile(args.phased)

    samples = list(phased.header.samples)

    if (
        samples != list(beagle.header.samples)
        or samples != list(allsites.header.samples)
    ):
        raise ValueError(
            "Sample names/order differ between inputs."
        )

    print(f"Samples: {len(samples)}", flush=True)

    # Use the all-sites header for reference contigs.
    # SNPs are reconstructed with GT only.
    header = allsites.header.copy()

    if "GT" not in header.formats:
        header.formats.add(
            "GT", 1, "String", "Genotype"
        )

    if "DP" not in header.formats:
        header.formats.add(
            "DP", 1, "Integer", "Read depth"
        )

    header.add_line(
        '##merge_allsites_note="SNP GT from phased '
        'VCFs; reference-only calls masked by DP"'
    )

    imp_iter = iter(beagle)
    noimp_iter = iter(phased)

    imp = next_or_none(imp_iter)
    noimp = next_or_none(noimp_iter)

    n_snp = 0
    n_invariant = 0
    n_excluded = 0

    n_original_invariant = 0
    n_recovered_invariant = 0
    n_reference_no_callable = 0

    # Group all-sites records by position so multiple
    # records at the same coordinate cannot create
    # duplicate output positions.
    def grouped_sites(vcf):
        group = []
        previous = None

        for rec in vcf:
            key = (rec.contig, rec.pos)

            if previous is not None and key != previous:
                yield previous, group
                group = []

            group.append(rec)
            previous = key

        if group:
            yield previous, group

    out_imp = pysam.VariantFile(
        args.imputed, "wz", header=header
    )
    out_noimp = pysam.VariantFile(
        args.noimpute, "wz", header=header
    )

    try:
        for (chrom, pos), records in grouped_sites(
            allsites
        ):
            # The existing phased VCF defines which
            # SNPs are included in both outputs.
            if imp is not None:
                if imp.contig == chrom and imp.pos < pos:
                    raise ValueError(
                        f"Unmatched phased SNP: "
                        f"{record_key(imp)}"
                    )

            has_phased_snp = (
                imp is not None
                and imp.contig == chrom
                and imp.pos == pos
            )

            if has_phased_snp:
                raw_refs = {r.ref for r in records}

                # Handle split biallelic SNPs, if any.
                while (
                    imp is not None
                    and imp.contig == chrom
                    and imp.pos == pos
                ):
                    if noimp is None:
                        raise ValueError(
                            "Non-imputed SNP input ended early."
                        )

                    if record_key(imp) != record_key(noimp):
                        raise ValueError(
                            "Phased SNP mismatch:\n"
                            f"  Beagle: {record_key(imp)}\n"
                            f"  Original: {record_key(noimp)}"
                        )

                    check_snp(imp)

                    if imp.ref not in raw_refs:
                        raise ValueError(
                            f"Reference mismatch at {chrom}:{pos}"
                        )

                    # Require that the phased ALT exists
                    # among the raw callset alleles.
                    raw_alts = {
                        a
                        for r in records
                        for a in (r.alts or ())
                    }

                    if not set(imp.alts).issubset(raw_alts):
                        raise ValueError(
                            f"ALT mismatch at {chrom}:{pos}: "
                            f"{imp.alts} vs {raw_alts}"
                        )

                    write_phased_snp(
                        imp, out_imp, samples
                    )
                    write_phased_snp(
                        noimp, out_noimp, samples
                    )

                    n_snp += 1
                    imp = next_or_none(imp_iter)
                    noimp = next_or_none(noimp_iter)

                continue

            # Invariant positions must have exactly one
            # record and no called alternate alleles.
            if (
                len(records) == 1
                and is_reference_only(records[0])
            ):
                source = records[0]

                written = write_invariant(
                    source,
                    out_imp,
                    out_noimp,
                    samples,
                    args.min_dp
                )

                if written:
                    n_invariant += 1

                    if source.alts is None:
                        n_original_invariant += 1
                    else:
                        n_recovered_invariant += 1

                else:
                    n_reference_no_callable += 1
                    n_excluded += 1

            else:
                # Exclude complex variants, multiple records
                # and positions with called alternate alleles
                # absent from the filtered phased SNP VCF.
                n_excluded += 1

            if (
                n_snp + n_invariant
            ) % 1000000 == 0 and (
                n_snp + n_invariant
            ) > 0:
                print(
                    f"Written {n_snp+n_invariant:,} sites",
                    flush=True
                )

        if imp is not None or noimp is not None:
            raise ValueError(
                "Phased SNP records remain unmatched."
            )

    finally:
        out_imp.close()
        out_noimp.close()
        allsites.close()
        beagle.close()
        phased.close()

    print("\nMERGE COMPLETED")
    print(f"Phased SNP records: {n_snp:,}")
    print(f"Original invariant positions: {n_original_invariant:,}")
    print(f"Recovered invariant positions: {n_recovered_invariant:,}")
    print(f"Total invariant positions: {n_invariant:,}")
    print(f"Reference candidates without callable GT: {n_reference_no_callable:,}")
    print(f"Excluded positions: {n_excluded:,}")
    print(f"Total records: {n_snp+n_invariant:,}")
    print(f"Imputed output: {args.imputed}")
    print(f"Non-imputed output: {args.noimpute}")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        sys.exit(1)
