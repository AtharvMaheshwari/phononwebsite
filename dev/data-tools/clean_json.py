import os
import glob
import gzip
import json

KEYS_TO_REMOVE = [
    'angular_momentum_x', 'angular_momentum_y', 'angular_momentum_z',
    'cycloidicity_x', 'cycloidicity_y', 'cycloidicity_z',
    'helicity',
    'pam_total', 'pam_rotation_only',
    'pam_total_uncompensated', 'pam_total_compensated',
    'crystal_symmetry', 'highsym_point_groups', 'segment_point_groups',
    'magnetic_moment_x', 'magnetic_moment_y', 'magnetic_moment_z'
]

def clean_file(filepath, dry_run=False):
    print(f"\nProcessing {filepath}")
    is_gz = filepath.endswith('.gz')
    opener = gzip.open if is_gz else open
    mode_r = 'rt'
    mode_w = 'wt'
    
    with opener(filepath, mode_r) as f:
        data = json.load(f)
        
    initial_keys = list(data.keys())
    initial_size = len(json.dumps(data))
    
    has_dynmat = 'dynamical_matrix' in data
    
    keys_removed = []
    
    # Remove PAM/Symmetry keys
    for k in KEYS_TO_REMOVE:
        if k in data:
            del data[k]
            keys_removed.append(k)
            
    # Remove vectors/eigenvalues only if dynamical_matrix is present
    if has_dynmat:
        for k in ['vectors', 'eigenvalues']:
            if k in data:
                del data[k]
                keys_removed.append(k)
    else:
        print(f"WARNING: {filepath} does NOT have a dynamical_matrix!")
        
    final_size = len(json.dumps(data))
    
    print(f"Initial size: {initial_size / 1024:.1f} KB")
    print(f"Final size:   {final_size / 1024:.1f} KB")
    print(f"Keys removed: {keys_removed}")
    
    if not dry_run:
        with opener(filepath, mode_w) as f:
            json.dump(data, f)
            
    return has_dynmat

if __name__ == "__main__":
    # Test on 1 material first
    test_file = "data/phonondb2017/mp-111.json.gz"
    clean_file(test_file, dry_run=True)
clean_file('data/contribdb/hbn_bulk/data.json', dry_run=True)
