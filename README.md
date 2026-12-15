# shortasm
Create De Bruijn assembly graphs out of any short reads. MVP short read assembler, single thread, follows the logic of the Coursera Genome Sequencing course.


#### How it works
- Count every k-mer in the reads. 2-bit encoded, canonical.
- Drop k-mers seen fewer than `--min-count` times. Most sequencing errors go away here.
- Build the de Bruijn graph.
  - Nodes are (k-1)-mers, edges are k-mers (prefix -> suffix).
  - Each k-mer goes in on both strands, as itself and as its reverse complement.
- Remove tips. Dead-end branches of at most k edges, usually errors near read ends.
- Contigs are the maximal non-branching paths.
  - Each contig shows up once per strand, only one is kept.
- Write contigs to FASTA. Prints contig count, total length, longest, N50.


#### Build and run
```
cargo build --release
./target/release/shortasm -r reads.fastq.gz -k 31 -m 3 -o contigs.fa
```
- `-r` reads, FASTA or FASTQ, gzipped is fine.
- `-k` k-mer size. Odd, 3 to 31. Default 31.
- `-m` minimum k-mer count. Default 2.
- `-o` output FASTA. Default `contigs.fa`.
- `cargo test` runs the course toy examples (string reconstruction, contig generation).


#### Python version
- `python_scripts/de_bruijn_graph_builder.py`, same steps on a networkx graph. Slower, easier to poke at.
- Reads have to be gzipped FASTQ.
```
cd python_scripts
uv run --with networkx --with biopython python de_bruijn_graph_builder.py --reads reads.fastq.gz --kmer 31 --min-count 3 --out contigs.fa
```


#### Sanity check
- Simulated 50 kb random genome, 30x, 100 bp reads, 0.5% errors.
  - `-m 3`: 1 contig, 49,975 bp, exact match to the genome.
  - `-m 2`: 72 contigs. 33 exact, covering 99.96% of the genome. The rest are error bubbles (see below).
- Rust and Python give the same contigs.


#### Not done yet
- Bubble popping. Errors seen twice make small side branches that break contigs. `-m 3` helps.
- Paired-end reads (paired de Bruijn graph).
- Eulerian path is there (`contig::eulerian_path`) but only used in tests. Real reads never give a clean one.
- `KmerIter` and `count.rs` are in progress. `mod count;` is commented out in `main.rs` until they compile.


#### Data for testing obtained from these sources: 
- https://github.com/hartwigmedical/testdata/tree/master/100k_reads_hiseq/TESTX


#### Literature source
- https://www.coursera.org/learn/assembling-genomes
- https://www.cs.jhu.edu/~langmea/resources/lecture_notes/assembly_dbg.pdf
