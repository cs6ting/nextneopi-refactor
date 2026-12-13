"""Read release-matched Ensembl VEP cache tiles without running VEP."""

from bisect import bisect_left
from collections import defaultdict
from itertools import accumulate
import json
from pathlib import Path
import re
from subprocess import PIPE, Popen
from tempfile import TemporaryFile

from .transcript_consequences import _core_chrom
from .vep_proteins import _annotation_entries, _layout, _read_vcf


_TILE = re.compile(r"^(\d+)-(\d+)(_reg)?\.gz$")
_VARIANT_TILE = re.compile(r"^(\d+)-(\d+)_var\.gz$")
_CACHE_COLUMNS = (
    "transcript", "mane_select", "mane_plus_clinical", "canonical", "appris", "tsl", "biotype",
    "ccds", "length", "source", "chromosome", "mature_mirna", "wildtype_protein",
    "hgnc_id", "symbol_source", "MANE_SELECT", "MANE_PLUS_CLINICAL", "CCDS", "ENSP", "SWISSPROT",
    "TREMBL", "UNIPARC", "UNIPROT_ISOFORM", "GENE_PHENO", "cds_flags",
)
_PROTEIN_COLUMNS = ("SIFT_MATRIX", "POLYPHEN_MATRIX", "PROTEIN_DOMAINS", "NCRNA_STRUCTURE")
_REGULATORY_COLUMNS = ("chromosome", "start", "end", "feature", "biotype", "feature_type",
                       "motif_name", "strand")

# Storable is Perl's serialization format. Disable blessing, ties and
# serialized-code evaluation, and send only the fields used by Python.
_DECODE_STORABLE = r"""
use strict;
use warnings;
use File::Temp qw(tempfile);
use IO::Uncompress::Gunzip qw(gunzip $GunzipError);
use JSON::PP qw(decode_json encode_json);
use MIME::Base64 qw(encode_base64);
use Storable qw(fd_retrieve);

{
    no warnings 'once';
    $Storable::Eval = 0;
    $Storable::flags = 0;
}
my $request = decode_json(do { local $/; <STDIN> });
my $selected = $request->{selected};
my $predictions = $request->{predictions};

sub scalar_value {
    return defined $_[0] && !ref $_[0] ? "$_[0]" : '';
}

sub cdna_position {
    my ($exon, $within, $strand, $exons) = @_;
    return '' unless ref($exon) eq 'HASH' && defined($within);
    my $offset = 0;
    for my $block (sort { $strand * ($a->[0] <=> $b->[0]) } @$exons) {
        if ($block->[0] == $exon->{start} && $block->[1] == $exon->{end}) {
            return $offset + $within;
        }
        $offset += $block->[1] - $block->[0] + 1;
    }
    return '';
}

for my $job (@{$request->{tiles}}) {
    my ($path, $kind) = @$job;
    my ($stream, $temporary) = tempfile(UNLINK => 1);
    binmode $stream;
    gunzip $path => $stream, AutoClose => 0 or die "$path: $GunzipError";
    seek($stream, 0, 0) or die "$path: $!";
    my $tile = eval { fd_retrieve($stream, 0) };
    die "$path: " . ($@ || "invalid cache tile") unless ref($tile) eq 'HASH';
    close $stream or die "$path: $!";
    unlink $temporary;
    for my $chromosome (sort keys %$tile) {
        my $contents = $tile->{$chromosome};
        if ($kind eq 'regulatory') {
            next unless ref($contents) eq 'HASH';
            for my $feature (@{$contents->{RegulatoryFeature} // []}) {
                print encode_json([$kind, $chromosome, map {scalar_value($feature->{$_})}
                                   qw(start end stable_id feature_type)]), "\n";
            }
            for my $feature (@{$contents->{MotifFeature} // []}) {
                my $matrix = $feature->{binding_matrix} // $feature->{_binding_matrix} // {};
                $matrix = {} unless ref($matrix) eq 'HASH';
                my $motif = $matrix->{name} // $feature->{motif_name} // $matrix->{stable_id};
                print encode_json(['motif', $chromosome, map(scalar_value($feature->{$_}),
                                   qw(start end stable_id feature_type)), scalar_value($motif),
                                   scalar_value($feature->{strand})]), "\n";
            }
            next;
        }
        die "$path: invalid transcript collection for $chromosome" unless ref($contents) eq 'ARRAY';
        for my $transcript (@$contents) {
            my $name = scalar_value($transcript->{stable_id});
            next unless length($name);
            $name .= "." . $transcript->{version} if defined($transcript->{version}) && $name !~ /\.\d+$/;
            next if defined($selected) && !$selected->{$name};
            my @attributes = map {[scalar_value($_->{code}), scalar_value($_->{value})]}
                              @{$transcript->{attributes} // []};
            my @exons = map {[$_->{start}, $_->{end}]} grep {defined($_->{start}) && defined($_->{end})}
                        @{$transcript->{_trans_exon_array} // []};
            my $variation = $transcript->{_variation_effect_feature_cache} // {};
            my $translation = $transcript->{translation} // {};
            $translation = {} unless ref($translation) eq 'HASH';
            my $strand = $transcript->{strand} // 1;
            my %cdna;
            for my $side (qw(start end)) {
                my $field = 'cdna_coding_' . $side;
                my $exon = $translation->{$side . '_Exon'} // $translation->{$side . '_exon'};
                $cdna{$field} = scalar_value($transcript->{$field} // $variation->{$field});
                $cdna{$field} ||= cdna_position($exon, $translation->{$side}, $strand, \@exons);
            }
            my @matrices;
            my @domains;
            if ($predictions) {
                for my $method (qw(sift polyphen_humvar)) {
                    my $mat = $variation->{protein_function_predictions}{$method} // {};
                    push @matrices, encode_base64($mat->{matrix} // '', '');
                }
                @domains = map {[$_->{start}, $_->{end}, scalar_value(($_->{analysis} // {})->{_display_label}),
                                  scalar_value($_->{hseqname})]} @{$variation->{protein_features} // []};
            }
            print encode_json([$kind, $chromosome, $name, {
                attributes => \@attributes, exons => \@exons, matrices => \@matrices, domains => \@domains,
                peptide => scalar_value($variation->{peptide}),
                translation_id => scalar_value($translation->{stable_id}),
                translation_version => scalar_value($translation->{version}),
                %cdna,
                translateable_length => $transcript->{translation}
                                         ? length($variation->{translateable_seq} // '') : 0,
                map {$_ => scalar_value($transcript->{$_})}
                qw(strand biotype is_canonical _gene_hgnc_id _gene_symbol_source _ccds _protein
                   _swissprot _trembl _uniparc _uniprot_isoform _gene_phenotype
                   _gene_stable_id _gene_version _gene_symbol)
            }]), "\n";
        }
    }
}
"""


def release_root(path: Path, *, version="113", assembly="GRCh38"):
    """Accept either the release directory itself or the enclosing VEP root."""
    release = path / "homo_sapiens" / f"{version}_{assembly}"
    for candidate in (path, release):
        if candidate.is_dir() and (candidate / "info.txt").is_file():
            return candidate
    return None


def cache_files(root: Path):
    """Enumerate release files that enter native annotation or variant lookup."""
    yield root / "info.txt"
    for chrom in sorted(root.iterdir()):
        if not chrom.is_dir():
            continue
        for path in sorted(chrom.iterdir()):
            if (_TILE.fullmatch(path.name) or _VARIANT_TILE.fullmatch(path.name)
                    or path.name in {"all_vars.gz", "all_vars.gz.tbi", "all_vars.gz.csi"}):
                if path.is_file():
                    yield path


def has_variant_layout(root):
    with (root / "info.txt").open(encoding="utf-8") as stream:
        return any(line.startswith("variation_cols\t") for line in stream)


def _query_spans(source, padding=5000):
    grouped = defaultdict(list)
    with _read_vcf(source) as stream:
        for line in stream:
            if line.startswith("#") or not line.strip():
                continue
            chrom, position, _, ref, _, _, _, info, *_ = line.rstrip("\r\n").split("\t", 8)
            start = int(position)
            stop = start + len(ref) - 1
            for field in info.split(";"):
                if field.startswith("END=") and field[4:].isdigit():
                    stop = max(stop, int(field[4:]))
            grouped[_core_chrom(chrom)].append((max(1, start - padding), stop + padding))
    return {chrom: (tuple(start for start, _ in ordered), tuple(accumulate((stop for _, stop in ordered), max)))
            for chrom, spans in grouped.items() if (ordered := sorted(spans))}


def _tiles(root, source, transcript, regulatory):
    spans = _query_spans(source)
    tiles = []
    for directory in sorted(root.iterdir()):
        region = spans.get(_core_chrom(directory.name))
        if not directory.is_dir() or region is None:
            continue
        starts, ends = region
        for path in sorted(directory.iterdir()):
            if (match := _TILE.fullmatch(path.name)) is None:
                continue
            first, last = int(match[1]), int(match[2])
            kind = "regulatory" if match[3] else "transcript"
            if (kind == "transcript" and not transcript) or (kind == "regulatory" and not regulatory):
                continue
            index = bisect_left(ends, first)
            if index < len(starts) and starts[index] <= last:
                tiles.append((directory.name, first, last, str(path), kind))
    return [(path, kind) for _, _, _, path, kind in sorted(tiles)]


def _decode(tiles, *, selected=None, predictions=False, perl="perl"):
    if not tiles:
        return
    request = {"tiles": tiles, "selected": dict.fromkeys(selected, 1) if selected is not None else None,
               "predictions": predictions}
    with TemporaryFile() as incoming, TemporaryFile() as errors:
        incoming.write(json.dumps(request).encode("utf-8"))
        incoming.seek(0)
        with Popen([str(perl), "-e", _DECODE_STORABLE], stdin=incoming, stdout=PIPE, stderr=errors) as runtime:
            try:
                for line in runtime.stdout:
                    yield json.loads(line)
                if runtime.wait():
                    errors.seek(0)
                    detail = errors.read(8192).decode("utf-8", errors="replace").strip()
                    raise ValueError(f"Could not read original VEP cache: {detail}")
            finally:
                if runtime.poll() is None:
                    runtime.kill()


def _mature_intervals(spans, exons, reverse):
    mapped = []
    for span in spans:
        match = re.search(r"(\d+)-(\d+)", span)
        if match is None:
            continue
        start, stop = int(match[1]) - 1, int(match[2])
        offset = 0
        for left, right in sorted(exons, reverse=reverse):
            left, right = int(left) - 1, int(right)
            local_start = max(0, start - offset)
            local_stop = min(stop - offset, right - left)
            if local_start < local_stop:
                a, b = (right - local_stop, right - local_start) if reverse else (left + local_start, left + local_stop)
                mapped.append(f"{a}-{b}")
            offset += right - left
    return ",".join(mapped)


def _metadata(chromosome, name, data, predictions):
    codes = defaultdict(list)
    for code, value in data["attributes"]:
        codes[code].append(value)
    attrs = {code: values[0] for code, values in codes.items()}
    tsl = re.search(r"(?:tsl)?([1-5])\b", attrs.get("TSL", ""))
    exons = [(int(left), int(right)) for left, right in data["exons"] if left is not None and right is not None]
    length = data["translateable_length"] or sum(right - left + 1 for left, right in exons)
    biotype = data["biotype"]
    row = dict.fromkeys(_CACHE_COLUMNS, "")
    row.update(transcript=name, chromosome=chromosome, biotype=biotype, length=str(length), source="ensembl",
               mane_select=str(int("MANE_Select" in attrs)), mane_plus_clinical=str(int("MANE_Plus_Clinical" in attrs)),
               canonical="1" if data["is_canonical"] not in {"", "0", "-"} else "0",
               appris=attrs.get("appris", ""), tsl=tsl[1] if tsl else "",
               ccds="1" if data["_ccds"] not in {"", "-"} else "0",
               mature_mirna=_mature_intervals(codes["miRNA"], exons, data["strand"] == "-1") if biotype == "miRNA" else "",
               wildtype_protein=data["peptide"], hgnc_id=data["_gene_hgnc_id"].removeprefix("-"),
               symbol_source=data["_gene_symbol_source"].removeprefix("-"),
               MANE_SELECT=attrs.get("MANE_Select", ""), MANE_PLUS_CLINICAL=attrs.get("MANE_Plus_Clinical", ""),
               CCDS=data["_ccds"], ENSP=data["_protein"], SWISSPROT=data["_swissprot"], TREMBL=data["_trembl"],
               UNIPARC=data["_uniparc"], UNIPROT_ISOFORM=data["_uniprot_isoform"],
               GENE_PHENO="1" if data["_gene_phenotype"] not in {"", "0", "-"} else "",
               cds_flags=",".join(code for code in codes if code.startswith("cds_")))
    if predictions:
        domains = []
        for begin, end, name, identifier in data["domains"]:
            if begin is not None and end is not None:
                label = re.sub(r"[\s;=]", "_", ":".join(filter(None, (name, identifier))))
                domains.append(f"{begin},{end},{label}")
        row.update(zip(_PROTEIN_COLUMNS, (*data["matrices"], ";".join(domains),
                                          re.sub(r"\s", " ", attrs.get("ncRNA", ""))), strict=True))
    gene, protein = data["_gene_stable_id"], data["translation_id"]
    if gene and data["_gene_version"] and "." not in gene:
        gene += "." + data["_gene_version"]
    if protein and data["translation_version"] and "." not in protein:
        protein += "." + data["translation_version"]
    row.update(cache_exons=tuple((start - 1, end) for start, end in exons), cache_strand=data["strand"],
               cache_gene_id=gene, cache_gene_name=data["_gene_symbol"], cache_protein_id=protein or data["_protein"],
               cache_cdna_start=data["cdna_coding_start"], cache_cdna_end=data["cdna_coding_end"])
    return row


def load_region_cache(root, source, *, transcript=True, regulatory=False, selected=None, predictions=False, perl="perl"):
    """Decode only tiles overlapping the input and return native metadata and intervals."""
    metadata, features = {}, {}
    for kind, chromosome, *record in _decode(_tiles(root, source, transcript, regulatory),
                                              selected=selected, predictions=predictions, perl=perl):
        if kind == "transcript":
            name, data = record
            if name not in metadata:
                metadata[name] = _metadata(chromosome, name, data, predictions)
        else:
            start, end, name, biotype, *extras = record
            if name and start.isdigit() and end.isdigit():
                motif, strand = extras if extras else ("", "")
                feature_type = "MotifFeature" if kind == "motif" else "RegulatoryFeature"
                features.setdefault((chromosome, name, feature_type), dict(zip(
                    _REGULATORY_COLUMNS, (chromosome, start, end, name, biotype, feature_type, motif, strand),
                    strict=True)))
    return metadata, tuple(features.values())


def annotated_transcripts(source):
    with _read_vcf(source) as stream:
        column = None
        names = set()
        for line in stream:
            if line.startswith("##INFO=<ID=CSQ,"):
                layout = _layout(line)
                column = layout.index("Feature") if "Feature" in layout else None
            elif column is not None and not line.startswith("#") and line.strip():
                info = line.split("\t", 8)[7]
                for _, values in _annotation_entries(info):
                    for value in values:
                        fields = value.split("|")
                        if len(fields) > column and fields[column]:
                            names.add(fields[column])
    return names
