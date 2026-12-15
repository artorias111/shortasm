mod cli;
// mod count;
mod contig;
mod graph;
mod kmer;

use clap::Parser;
use cli::Args;
use graph::Graph;

fn main() -> anyhow::Result<()> {
    let args = Args::parse();

    if args.kmer % 2 == 0 || args.kmer < 3 || args.kmer > 31 {
        anyhow::bail!("k must be odd, between 3 and 31, got {}", args.kmer);
    }
    let k = args.kmer as usize;

    println!(
        "Your short reads file is {}, and your k-mer size is {}",
        args.reads, args.kmer
    );

    let counts = graph::count_kmers(&args.reads, k)?;
    let solid = graph::solid_kmers(&counts, args.min_count);
    println!(
        "distinct k-mers: {}, solid (count >= {}): {}",
        counts.len(),
        args.min_count,
        solid.len()
    );

    let mut g = Graph::from_solid(&solid, k);
    println!(
        "graph: {} nodes, {} edges (both strands)",
        g.nodes().len(),
        g.edge_count()
    );

    let tips = g.remove_tips(k);
    println!("removed {tips} tip edges");

    let paths = contig::maximal_non_branching_paths(&g);
    let paths = contig::drop_rc_duplicates(paths, g.node_len);
    let mut contigs = Vec::new();
    for path in &paths {
        contigs.push(contig::path_to_seq(path, g.node_len));
    }
    contigs.sort_by_key(|seq| seq.len());
    contigs.reverse();

    let mut lengths = Vec::new();
    let mut total = 0;
    for seq in &contigs {
        lengths.push(seq.len());
        total += seq.len();
    }
    println!(
        "contigs: {}, total length: {}, longest: {}, N50: {}",
        contigs.len(),
        total,
        lengths.first().unwrap_or(&0),
        contig::n50(&lengths)
    );

    contig::write_fasta(&contigs, &args.out)?;
    println!("wrote {}", args.out);

    Ok(())
}
