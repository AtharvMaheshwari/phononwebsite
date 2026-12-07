import json, gzip, sys, os, glob
import multiprocessing
import time

def round_floats(o, decimals=5):
    if isinstance(o, float):
        return round(o, decimals)
    elif isinstance(o, dict):
        return {k: round_floats(v, decimals) for k, v in o.items()}
    elif isinstance(o, list):
        return [round_floats(v, decimals) for v in o]
    elif isinstance(o, tuple):
        return tuple(round_floats(v, decimals) for v in o)
    return o

def process_file(filepath):
    if filepath.endswith('models.json'):
        return 0
        
    try:
        is_gz = filepath.endswith('.gz')
        opener = gzip.open if is_gz else open
        
        with opener(filepath, 'rt') as f:
            d = json.load(f)
            
        keep = {
            'name', 'natoms', 'lattice', 'atom_types', 'atom_numbers', 'formula',
            'qpoints', 'repetitions', 'atom_pos_red', 'atom_pos_car', 'masses',
            'distances', 'highsym_qpts', 'line_breaks', 'average_mass',
            'mode_amplitude_convention', 'segment_nqpoint'
        }
        
        if 'dynamical_matrix' in d:
            keep.add('dynamical_matrix')
        else:
            keep.add('vectors')
            keep.add('eigenvalues')
            
        d_new = {k: d[k] for k in keep if k in d}
        d_rounded = round_floats(d_new, decimals=5)
        
        with opener(filepath, 'wt') as f:
            json.dump(d_rounded, f, separators=(',', ':'))
            
        return 1
    except Exception as e:
        return 0

if __name__ == "__main__":
    files = glob.glob('data/**/*.json*', recursive=True)
    files = [f for f in files if f.endswith('.json') or f.endswith('.json.gz')]
    
    print(f"Found {len(files)} files. Starting aggressive compression...")
    start_time = time.time()
    
    success = 0
    with multiprocessing.Pool(multiprocessing.cpu_count()) as pool:
        for i, res in enumerate(pool.imap_unordered(process_file, files)):
            success += res
            if (i+1) % 100 == 0:
                elapsed = time.time() - start_time
                print(f"Processed {i+1}/{len(files)} files in {elapsed:.1f}s...")
                sys.stdout.flush()
                
    print(f"Done. Processed {success} files successfully out of {len(files)}.")
