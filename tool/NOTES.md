# Hearthstone Caller 0.1.0

Hearthstone Caller is a self-contained germline small-variant caller written
for this benchmark. It does not invoke or incorporate another variant caller.

## Algorithm

The native C++ executable reads the FASTA directly and streams the BGZF BAM
through the zlib runtime. It parses the BAM header and selects an Illumina,
PacBio HiFi, or Oxford Nanopore error model from the first `PL` field on an
`@RG` line (default Illumina). Unmapped, QC-failed, duplicate, secondary, and
supplementary alignments are excluded. It trims aligned read ends, filters low
base-quality observations, avoids double-counting Illumina mate overlaps, and
retains mapping-quality-stratified evidence so convincing variants in
low-mappability regions are still callable.

SNV candidates come from compact four-allele pileups. Insertions and deletions
come from CIGAR gaps, are restricted to short alleles, and are left-normalized
against the supplied reference before evidence is combined. Repeated indel
observations track mapping-quality, flanking/base quality, and orientation.
This normalization consolidates aligner gap placements in homopolymers and
short tandem repeats. Calls require platform-specific alternate count and
allele-fraction evidence, with lower absolute-count requirements at low depth.
Marginal one-strand and wholly low-mapping-quality indels are rejected, while
high-fraction evidence is retained. The ONT model raises the evidence
requirement specifically for one-base gaps in longer homopolymers, where the
platform's residual errors are concentrated.

After candidate generation, a second streaming BAM pass considers only reads
that span a provisional indel. A reference haplotype and an alternate
haplotype are built from the supplied FASTA in a short window around each
candidate. The read segment is compared with both using a banded edit-distance
alignment. This consolidates alternative gap placements in repeats and
supplies a second, alignment-independent estimate of reference versus
alternate support at little cost because only candidate windows are aligned.

Diploid genotypes are selected from the observed allelic depths. A dominant
alternate fraction gives `1/1`, an approximately balanced reference/alternate
fraction gives `0/1`, and two independently supported SNV alternates give
`1/2`. Indel genotypes combine the CIGAR allelic fraction and the local
haplotype-alignment fraction, which is more robust than anchor depth alone in
repeats. The output QUAL is a platform-specific binomial log-likelihood-ratio
summary. All emitted variant records pass the evidence filters; a filtered
reference record is written only for a pathological input with no calls.

No GPU code is used. The current implementation is deterministic and uses one
CPU worker (within the requested thread allowance); `run.sh` accepts the
required thread-count argument.

## Build and development commands

Commands used from the submission workspace (the supplied data remained
read-only):

```bash
chmod +x variantcaller/build.sh variantcaller/run.sh
variantcaller/build.sh
/usr/bin/time -v variantcaller/run.sh ../dev/mini/reads.bam \
  ../dev/mini/ref.fa dev-out.vcf 8
python3 -c 'import sys; sys.path.insert(0,".."); from score import *; \
validate_vcf(Path("dev-out.vcf"), read_contig(Path("../dev/mini/ref.fa"),"chr20"))'
/usr/bin/time -f 'wall=%E cpu=%P rss=%MKB' variantcaller/run.sh \
  ../dev/mini/reads.bam ../dev/mini/ref.fa dev-finalish.vcf 8
python3 evaluate_dev.py dev-finalish.vcf
```

Development truth was used only for aggregate threshold evaluation and was
never read by the executable or included in the submission.
