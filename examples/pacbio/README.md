# Strategy I · PacBio reads

The complete Linux archive includes both files. The source-only archive omits them.
The relative paths below are resolved from the InDelMarker project root.

| File | Contents |
|---|---|
| `examples/pacbio/B73.chr3.fa` | Full chromosome 3 from Zm-B73-REFERENCE-NAM-5.0, record chr3, 238,017,767 bp |
| `examples/pacbio/Example hifi.fastq.gz` | 37,360 intact Ames21814 reads selected by overlap with chr3:195,000,000–201,400,000 |

The FASTQ is the Strategy I example from the CornMarker–Web home page.
The full reference sequence is also available through the B73 assembly at
<https://download.maizegdb.org/Zm-B73-REFERENCE-NAM-5.0/>.
Use the FASTA record name in the configuration. Line wrapping and header text
can change the file checksum without changing the chromosome sequence.

SHA-256 digests for the included files

```text
644e32395596a9462a14ebbcc2bda979af356659ae4d66f3245a10ac147b6f78  B73.chr3.fa
b66532f090ea54dea02f815cdf15dc49f36ed9270003cf7d1ea0bed0bfe88261  Example hifi.fastq.gz
```

Run `./indelmarker pacbio` after installation. Use the check in the top-level README
only for the supplied inputs, configuration and chromosome identifier.
