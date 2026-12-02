import sys,os,argparse
import numpy as np
import pandas as pd
import sample_labels

parser = argparse.ArgumentParser("makeigvsplit_trio.py")
parser.add_argument('-v', '--varfile', type=str, help='variant file including CHR, POS, END and SVID')
#parser.add_argument('-n', '--nestedrepeats', type=str, help='nested repeats sequences')
#parser.add_argument('-s', '--simplerepeats', type=str, help='simple repeats sequences')
#parser.add_argument('-e', '--emptytrack', type=str, help='empty track')
#parser.add_argument('-f', '--fasta', type=str, help='reference sequences')
#parser.add_argument('sample', type=str, help='name of sample to make igv on')
parser.add_argument('-fam_id','--fam_id', type=str, help='family to plot')
parser.add_argument('-p', '--ped', type=str, help='ped file')
#parser.add_argument('cram_list', type=str, help='comma separated list of all cram files to run igv on')
parser.add_argument('-samples', '--samples', type=str, help='List of all samples to run igv on')
parser.add_argument('-crams', '--crams', type=str, help='File of all cram files to run igv on')
parser.add_argument('-o', '--outdir', type=str, help = 'output folder')
parser.add_argument('-b', '--buff', type=str, help='length of buffer to add around variants', default=500)
parser.add_argument('-c', '--chromosome', type=str, help='name of chromosome to make igv on', default='all')
parser.add_argument('-i', '--igvfile', type=str, help='name of chromosome to make igv on', default='all')
parser.add_argument('-bam', '--bamfiscript', type=str, help='name of chromosome to make igv on', default='all')
parser.add_argument('-m', '--igvmaxwindow', type=str, help='max length of SV to appear in IGV', default=10e10)
parser.add_argument('--long_read', dest='long_read', action='store_true', help='render for long reads: omit viewaspairs (paired-end display is meaningless for long reads)')
parser.add_argument('--genome', type=str, help='reference genome fasta to load in IGV (needed for BAM/arbitrary references)', default=None)
parser.add_argument('--status_labels', dest='status_labels', action='store_true', help='label/order each BAM track by affected+carrier status (long-read); requires the varfile 6th column to hold the per-variant carrier sample list')
parser.add_argument('--annotation_beds', nargs='*', default=[], help='optional reference BED files to load as IGV feature tracks (e.g. segdups, N-gaps)')
parser.add_argument('--annotation_names', nargs='*', default=[], help='track labels for --annotation_beds, in the same order')
parser.add_argument('--genes', type=str, default=None, help='optional gene annotation file (gtf/gff3/bed/refGene) to load as an IGV gene track')
parser.add_argument('--soft_clip', type=str, default='true', help='show soft-clipped read bases as mismatches (true/false); default true')
parser.add_argument('--ins_window', type=int, default=500, help='total width (bp) of the IGV window centered on an insertion breakpoint; default 500')

args = parser.parse_args()


buff = int(args.buff)
#fasta = args.fasta
varfile = args.varfile
pedigree = args.ped
fam_id = args.fam_id
igv_max_window = args.igvmaxwindow
long_read = args.long_read
genome = args.genome
status_labels = args.status_labels
annotation_beds = args.annotation_beds
annotation_names = args.annotation_names
genes = args.genes
show_soft_clipped = str(args.soft_clip).strip().lower() in ('true', '1', 'yes', 't')
ins_window = args.ins_window

# per-sample relationship-role labels (Pro/Mo/Fa/Sib/MGM.../Rel), shared with the depth plot and
# the pedigree glyph so a track maps to the same individual on every surface
roles = sample_labels.assign_labels(pedigree).get(fam_id, {})


def status_rank(sample, affected, carriers):
    aff, car = sample in affected, sample in carriers
    return 0 if (aff and car) else (1 if car else (2 if aff else 3))


def sample_from_bam(path):
    b = os.path.basename(path)
    return b[:-4] if b.endswith(".bam") else os.path.splitext(b)[0]


outstring=os.path.basename(varfile)[0:-4]
bamdir="pe_bam"
outdir=args.outdir
igvfile=args.igvfile
bamfiscript=args.bamfiscript
###################################

#crams = args.crams
chromosome = args.chromosome
#nested_repeats = args.nestedrepeats
#simple_repeats = args.simplerepeats
#empty_track = args.emptytrack

def ped_info_readin(ped_file):
    out={}
    fin=open(ped_file)
    for line in fin:
        pin=line.strip().split()
        if not pin[1] in out.keys():
            out[pin[1]]=[pin[1]]
        if not(pin[2])==0:
            out[pin[1]].append(pin[2])
        if not(pin[3])==0:
            out[pin[1]].append(pin[3])
    fin.close()
    return out

def cram_info_readin(cram_file):
    out={}
    fin=open(cram_file)
    for line in fin:
        pin=line.strip().split()
        if not pin[0] in out.keys():
            out[pin[0]]=pin[1:]
    fin.close()
    return(out)

#ped_info = ped_info_readin(args.ped)
#cram_info = cram_info_readin(args.cram_list)

#If file inputs
cram_colnames = colnames=[ 'cram']
cram = pd.read_csv(args.crams, sep='\t', names= cram_colnames, header=None).replace(np.nan, '', regex=True)
cram_list = cram['cram'].tolist()
#cram_list = [c.replace('gs://', '/cromwell_root/') for c in cram_list_]

#sample_colnames = colnames=[ 'samples']
#sample = pd.read_csv(args.samples, sep='\t', names= sample_colnames, header=None).replace(np.nan, '', regex=True)
#samples_list = sample['samples'].tolist()

samples_list = args.samples.split(',')
#cram_list=args.crams.split(',')
mydict = {key:value for key, value in zip(samples_list,cram_list)}
ped = pd.read_csv(pedigree, sep='\t', header=None).replace(np.nan, '', regex=True)
ped = ped.iloc[:, :6]
ped.columns = ['FamilyID', 'IndividualID', 'FatherID', 'MotherID', 'Sex', 'Affected']
ped['FatherID'] = ped['FatherID'].astype(str)
ped['MotherID'] = ped['MotherID'].astype(str)
ped.Affected = pd.to_numeric(ped.Affected)
affected_samples = set(ped.loc[ped['Affected'] == 2, 'IndividualID'].astype(str))
# status mode reorders per-variant below; skip this whole-family reorder
for sample_id in (samples_list if not status_labels else []):
	if(ped.loc[(ped['IndividualID'] == sample_id)]['Affected'].iloc[0] == 2):
		if((ped.loc[(ped['IndividualID'] == sample_id)]['MotherID'].iloc[0] != '0' )| (ped.loc[(ped['IndividualID'] == sample_id)]['FatherID'].iloc[0] != '0' )):
			print(sample_id)
			proband_cram_file = mydict[sample_id]
			cram_list.remove(proband_cram_file)
			cram_list.insert(0, proband_cram_file)
		else:
			affected_cram_file = mydict[sample_id]
			cram_list.remove(affected_cram_file)
			cram_list.insert(1, affected_cram_file)
print(cram_list)

def build_tracks(carriers):
    """Ordered [(load_arg, squish_name)] for a carrier set. Each track is loaded through a
    symlink named `<role>.<sample>.bam` so IGV labels it by relationship role (Pro/Mo/Fa/...),
    matching the depth legend and pedigree. The role is per-sample constant, so the track set of
    a carrier group is identical across its variants -- which is what lets us load it once. In
    status mode the tracks are additionally ordered by affected+carrier status."""
    if status_labels:
        ordered = sorted(cram_list,
                         key=lambda c: (status_rank(sample_from_bam(c), affected_samples, carriers),
                                        cram_list.index(c)))
    else:
        ordered = cram_list
    tracks = []
    for c in ordered:
        s = sample_from_bam(c)
        link = roles.get(s, s) + "." + s + ".bam"
        if not os.path.lexists(link):
            os.symlink(os.path.abspath(c), link)
        for idx in (c + ".bai", (c[:-4] if c.endswith(".bam") else c) + ".bai"):
            if os.path.exists(idx):
                if not os.path.lexists(link + ".bai"):
                    os.symlink(os.path.abspath(idx), link + ".bai")
                break
        tracks.append((link, link))
    return tracks


def carrier_key(dat):
    """Group key: the carrier set (status mode) determines the track config. Non-status mode
    uses one fixed config for the whole family, so everything collapses to a single group."""
    if not status_labels:
        return frozenset()
    return frozenset(dat[5].split(',')) if len(dat) > 5 and dat[5] else frozenset()


# Read all variants, then bucket them by carrier set. Each variant still produces its own
# PNG(s) named by ID, so regrouping the render order does not change any output file.
groups = {}
group_order = []
with open(varfile, 'r') as f:
    for line in f:
        dat = line.rstrip().split("\t")
        Chr = dat[0]
        if not chromosome == 'all' and not Chr == chromosome:
            continue
        k = carrier_key(dat)
        if k not in groups:
            groups[k] = []
            group_order.append(k)
        groups[k].append(dat)

# variant-location feature track: a BED of every plotted variant, loaded at the top of each
# IGV panel to mark the variant without overlaying it. Coords are 0-based half-open, so a SNV
# (end == pos) becomes a 1 bp feature.
variant_track = "Variant.bed"
with open(variant_track, 'w') as vt:
    for k in group_order:
        for dat in groups[k]:
            vt.write("{}\t{}\t{}\t{}\n".format(dat[0], max(0, int(dat[1]) - 1), int(dat[2]), dat[3]))

with open(bamfiscript,'w') as h:
    h.write("#!/bin/bash\n")
    h.write("set -e\n")
    h.write("mkdir -p {}\n".format(bamdir))
    h.write("mkdir -p {}\n".format(outdir))
    with open(igvfile,'w') as g:
        for k in group_order:
            carriers = set(k)
            # new session per carrier group; load its BAM tracks + the (shared) annotation and
            # gene tracks exactly ONCE, then render every variant in the group without reloading.
            g.write('new\n')
            if genome:
                g.write('genome ' + genome + '\n')
            # keep annotation/gene feature tracks at a standard (collapsed) height
            g.write('preference EXPAND_FEATURE_TRACKS false\n')
            # no center line: it overlays the variant in tight (SNV/indel) windows
            g.write('preference SAM.SHOW_CENTER_LINE false\n')
            # cap read depth (~100x) so deep long-read pileups don't exhaust the JVM heap
            g.write('preference SAM.DOWNSAMPLE_READS true\n')
            g.write('preference SAM.SAMPLING_READ_LIMIT 100\n')
            # explicitly enable insertion markers + their size labels. IGV's default for
            # SHOW_INSERTION_MARKERS is FALSE and is only flipped on by the auto "Third
            # Generation" preset, which does not take effect in this headless batch, so
            # without these lines no insertion marker (and thus no bp-size label) renders.
            g.write('preference SAM.SHOW_INSERTION_MARKERS true\n')
            g.write('preference SAM.FLAG_LARGE_INDELS true\n')
            # show the soft-clipped portion of reads (rendered as colored mismatch bases) instead
            # of hiding it behind the small clip marker. IGV's default is FALSE, which cuts the read
            # off at the clip site; showing it exposes the clipped sequence (often the other side of
            # an SV breakpoint) for evaluation. Toggled by the --soft_clip input (default on).
            g.write('preference SAM.SHOW_SOFT_CLIPPED ' + ('true' if show_soft_clipped else 'false') + '\n')
            # put every track in one panel so load order sets vertical position. By default IGV
            # splits tracks into a top data panel (coverage+reads) and a bottom feature panel
            # (BEDs), which forces the variant track below the reads regardless of load order.
            g.write('preference IGV.single.track.pane true\n')
            # IGV caps a data panel's snapshot height at maxPanelHeight (default 1000 px). With
            # single.track.pane every sample's coverage+alignment rows stack in ONE panel, so a
            # multi-sample family overflows 1000 px and the LAST-loaded tracks (e.g. the father)
            # are silently clipped off the bottom of the PNG. Raise the cap to fit every track:
            # reads are downsampled to <=100 rows, at ~14 px/row in the tallest (INS expand) mode
            # plus a coverage row, ~1600 px/sample, with headroom for the variant/annotation/gene
            # tracks. maxPanelHeight only caps (IGV still sizes the image to actual content), so a
            # sparse family just yields a shorter image -- no whitespace padding.
            panel_h = 500 + 1600 * max(1, len(cram_list))
            g.write('maxPanelHeight ' + str(panel_h) + '\n')

            # ALL feature/annotation tracks (variant, annotation BEDs, genes) load before ANY
            # BAM. IGV's single-track-pane panel silently drops whichever tracks sit at the
            # panel boundary when feature and alignment loads are interleaved (e.g. a feature
            # track loaded before some BAMs and after others) -- verified empirically: grouping
            # all feature loads together ahead of all BAM loads is the only order that renders
            # every track intact.
            #
            # variant track first so it sits ABOVE the read tracks, marking the variant without
            # overlaying it. `expand` gives each variant its own row so nearby variants don't
            # blend onto one line.
            g.write('load ' + variant_track + '\n')
            g.write('expand ' + variant_track + '\n')

            # reference annotation tracks (segdups, N-gaps, ...) so IGV-only variants
            # still show them; symlink to the given name for a clean track label
            for i, abed in enumerate(annotation_beds):
                ext = ".bed.gz" if abed.endswith(".bed.gz") else (os.path.splitext(abed)[1] or ".bed")
                if annotation_names and i < len(annotation_names):
                    alink = annotation_names[i] + ext
                    if not os.path.lexists(alink):
                        os.symlink(os.path.abspath(abed), alink)
                    g.write('load ' + alink + '\n')
                else:
                    g.write('load ' + os.path.abspath(abed) + '\n')
            # gene annotation track
            if genes:
                g.write('load ' + os.path.abspath(genes) + '\n')

            # track the loaded read files so we can re-squish just their alignment tracks
            # after a blanket collapse (see snapshot block)
            loaded_bams = []
            for load_arg, squish_name in build_tracks(carriers):
                g.write('load ' + load_arg + '\n')
                loaded_bams.append(squish_name)

            for dat in groups[k]:
                Chr=dat[0]
                Start=int(dat[1])
                End=int(dat[2])
                ID=dat[3]
                Length=End-Start

                Length_total=int(Length+(Length)*1.5)

                SVTYPE = dat[4].upper() if len(dat) > 4 else ''
                # true allele length, from varfile column 7 (written by
                # reformat_variants_for_visualization.py). An insertion consumes no reference, so
                # its END is collapsed to POS and the End-Start span above is always 0 -- this
                # column is the only place the real inserted length survives. It is absent from
                # older varfiles, hence the None fallback below.
                SVLEN = None
                if len(dat) > 6 and dat[6] not in ('', '.'):
                    try:
                        SVLEN = abs(int(dat[6]))
                    except ValueError:
                        SVLEN = None

                # insertions need the per-read insertion-size label, which IGV only paints when a
                # read row is tall enough (~>=8 px). Squished rows (5 px) drop the number, so render
                # INS carrier tracks expanded (14 px); other SV types stay squished to stay compact.
                read_display = 'expand' if SVTYPE == 'INS' else 'squish'

                # long-read reads are noisy at the per-read indel level, so suppress indels smaller
                # than the variant we came to look at. Scale the cutoff to the variant's own size
                # so a deliberately plotted small indel is never hidden by the noise filter.
                if long_read:
                    # Size off SVLEN, not the End-Start span: the span is 0 for every INS
                    # regardless of the inserted length. An INS with no svlen column (older
                    # varfile) has an unknowable size -- treat it as large, which is right for the
                    # large insertions that dominate long-read candidate lists.
                    if SVLEN is not None:
                        event_size = SVLEN
                    elif SVTYPE == 'INS':
                        event_size = None
                    else:
                        event_size = Length

                    # indel_floor is the smallest per-read indel IGV will draw: it renders an indel
                    # only when its size >= SAM.SMALL_INDEL_BP_THRESHOLD. 0 means draw everything.
                    if event_size is None or event_size >= 10:
                        indel_floor = 5
                    elif event_size >= 5:
                        indel_floor = 2
                    else:
                        indel_floor = 0

                    if indel_floor:
                        g.write('preference SAM.HIDE_SMALL_INDEL true\n')
                        g.write('preference SAM.SMALL_INDEL_BP_THRESHOLD '+str(indel_floor)+'\n')
                    else:
                        g.write('preference SAM.HIDE_SMALL_INDEL false\n')
                    # SAM.LARGE_INSERTIONS_THRESOLD (IGV's actual, misspelled key) gates the size
                    # label, which IGV paints only when size > the value -- one *below* the hide
                    # cutoff, so every insertion that is drawn also carries its size label, and
                    # nothing hidden leaves a stray label behind.
                    g.write('preference SAM.LARGE_INSERTIONS_THRESOLD '+str(max(0, indel_floor - 1))+'\n')

                if SVTYPE == 'INS':
                    # An insertion consumes NO reference, so the varfile END = POS + inserted_length
                    # is not a real genomic span and the read CIGAR I sits at a single point near
                    # POS. Plot a fixed 500 bp window centered on the annotated breakpoint (Start)
                    # rather than the (huge, lopsided) span-driven window: broad enough to show
                    # local context on both sides -- so a CIGAR I that landed a bit off the
                    # annotated site is still in view -- and to render the insertion-size label.
                    # Window width is the --ins_window input (default 500 bp), split around Start.
                    half = max(1, ins_window // 2)
                    Start_Buff = max(1, Start - half)
                    End_Buff = Start + half
                    g.write('goto '+Chr+":"+str(Start_Buff)+'-'+str(End_Buff)+'\n')
                    if not long_read:
                        g.write('viewaspairs\n')
                    g.write('collapse\n')
                    for _bam in loaded_bams:
                        g.write(read_display + ' ' + _bam + ' Alignments\n')
                    g.write('snapshotDirectory '+outdir+'\n')
                    g.write('snapshot '+fam_id+'_'+ID+'.png\n' )
                elif Length_total<int(igv_max_window):
                    # dynamic flanks (25% of the event length) with a 20 bp floor, so small
                    # variants get a tight IGV-minimal window and larger ones scale up
                    flank = max(20, int(Length * 0.25))
                    Start_Buff = max(1, Start - flank)
                    End_Buff = End + flank
                    g.write('goto '+Chr+":"+str(Start_Buff)+'-'+str(End_Buff)+'\n')
                    if Length<=50:
                        g.write('sort base\n')
                    if not long_read:
                        g.write('viewaspairs\n')
                    g.write('collapse\n')
                    for _bam in loaded_bams:
                        g.write(read_display + ' ' + _bam + ' Alignments\n')
                    g.write('snapshotDirectory '+outdir+'\n')
                    g.write('snapshot '+fam_id+'_'+ID+'.png\n' )
                else:
                    # split view: one snapshot per breakpoint window; the variant track marks
                    # each junction at its feature edge. Clamp to 1 like the other views: a
                    # breakpoint within `buff` of the chromosome start (e.g. a CNV called from
                    # pos 0) would otherwise send IGV a negative coordinate.
                    g.write('goto '+Chr+":"+str(max(1, Start-buff))+'-'+str(Start+buff)+'\n')
                    if not long_read:
                        g.write('viewaspairs\n')
                    g.write('collapse\n')
                    for _bam in loaded_bams:
                        g.write(read_display + ' ' + _bam + ' Alignments\n')
                    g.write('snapshotDirectory '+outdir+'\n')
                    g.write('snapshot '+fam_id+'_'+ID+'.left.png\n' )
                    g.write('goto '+Chr+":"+str(max(1, End-buff))+'-'+str(End+buff)+'\n')
                    if not long_read:
                        g.write('viewaspairs\n')
                    g.write('collapse\n')
                    for _bam in loaded_bams:
                        g.write(read_display + ' ' + _bam + ' Alignments\n')
                    g.write('snapshotDirectory '+outdir+'\n')
                    g.write('snapshot '+fam_id+'_'+ID+'.right.png\n' )
        g.write('exit\n')