from pathlib import Path
import math


PVAL_COLUMN = "p_lrt"


def _extract_top_hit( table_path, context_label):
    """Extract the row with the lowest p_lrt value from a GEMMA results file.

    @param table_path Path to the GEMMA association results file
    @param context_label Label for logging/error messages
    @return Tuple of (header list, best row list) or None if file is empty/missing
    """
    path = Path( table_path)
    if not path.exists() or path.stat().st_size == 0:
        return None

    header = None
    best_row = None
    fallback_row = None
    best_score = math.inf
    pval_idx = None

    with path.open() as handle:
        for line in handle:
            stripped = line.strip()
            if not stripped:
                continue
            if header is None:
                header = stripped.split()
                lowered = [col.lower() for col in header]
                if PVAL_COLUMN.lower() in lowered:
                    pval_idx = lowered.index( PVAL_COLUMN.lower())
                else:
                    print( f"[{context_label}] p-value column '{PVAL_COLUMN}' not found in {path}; defaulting to first row ordering.")
                continue

            parts = stripped.split()
            if not parts:
                continue
            if fallback_row is None:
                fallback_row = parts

            if pval_idx is None or pval_idx >= len( parts):
                if best_row is None:
                    best_row = parts
                continue

            try:
                value = float( parts[pval_idx])
            except ValueError:
                continue

            if math.isnan( value):
                continue

            if value < best_score:
                best_score = value
                best_row = parts

    if header is None:
        return None

    if best_row is None:
        best_row = fallback_row

    if best_row is None:
        return header, []

    if len( best_row) < len( header):
        best_row = best_row + ["NA"] * (len( header) - len( best_row))
    elif len( best_row) > len( header):
        best_row = best_row[:len( header)]

    return header, best_row


def _write_top_hits_table( input_paths, output_file, context_label):
    """Write consolidated top hits table from multiple gene result files.

    @param input_paths List of paths to GEMMA association result files
    @param output_file Path for output consolidated table
    @param context_label Label for logging/error messages
    """
    unique_inputs = sorted( {Path( str( p)) for p in input_paths})
    rows = []
    header = None

    for path in unique_inputs:
        gene = path.parent.name
        parsed = _extract_top_hit( path, context_label)
        if not parsed:
            rows.append( (gene, None))
            continue

        current_header, row = parsed
        if not current_header:
            rows.append( (gene, None))
            continue

        if header is None:
            header = current_header
        elif len( current_header) != len( header):
            print( f"[{context_label}] Header mismatch in {path}; skipping this gene.")
            rows.append( (gene, None))
            continue

        rows.append( (gene, row if row else None))

    out_path = Path( output_file)
    out_path.parent.mkdir( parents=True, exist_ok=True)

    with out_path.open( 'w') as handle:
        if header is None:
            handle.write( 'gene\n')
            for gene, _ in rows:
                handle.write( f"{gene}\n")
            return

        handle.write( 'gene\t' + '\t'.join( header) + '\n')
        for gene, row in rows:
            row_vals = row if row else ['NA'] * len( header)
            handle.write( f"{gene}\t" + '\t'.join( row_vals) + '\n')


rule collect_main_effect_top_hits:
    input:
        ASSOC_TARGETS
    output:
        tops = "results/mainEffect_topSNPs.tsv"
    run:
        _write_top_hits_table( list( input), output.tops, 'collect_main_effect_top_hits')


rule collect_interaction_top_hits:
    input:
        INTERACTION_TARGETS
    output:
        tops = "results/interaction_topSNPs.tsv"
    run:
        _write_top_hits_table( list( input), output.tops, 'collect_interaction_top_hits')
