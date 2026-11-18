#!/usr/bin/env python3
"""Dense-matrix inventory only. NOT an instantiated QC-CC SDP."""
import json

def main():
    dims=[]
    for n in [1,2,3,4]:
        # Intermediate history W_h: P (dim4), n inputs (2^n), n-1 past outputs (2^(n-1))
        count={1:4,2:12,3:24,4:24}[n]
        d=4*2**(2*n-1)
        dims.append({'stage':n,'history_count':count,'candidate_Hilbert_dim':d,
                     'per_dense_PSD_complex128_MiB':round((d*d*16)/1024**2,3),
                     'aggregate_MiB':round(count*d*d*16/1024**2,3)})
    # Terminal history W_{h,F}, potentially 24 terms; these may be eliminated/reduced.
    terminal=4*2**4*2**4*4
    dims.append({'stage':'terminal','history_count':24,'candidate_Hilbert_dim':terminal,
                 'per_dense_PSD_complex128_MiB':round((terminal**2*16)/1024**2,3),
                 'aggregate_MiB':round(24*terminal**2*16/1024**2,3)})
    print(json.dumps({'status':'UNVALIDATED_DIMENSION_INVENTORY',
         'warning':'Candidate upper-scale blocks, not actual solver matrix list; source Proposition 5 slot mapping remains blocking.',
         'FO_base_4slots_dim':2**8, 'FO_full_control_target_dim':2**12,
         'FO_full_control_target_dense_complex128_MiB':256,
         'QC_CC_candidate_history_blocks':dims,
         'total_hypothetical_dense_MiB':round(sum(x['aggregate_MiB'] for x in dims),3)},indent=2))
if __name__=='__main__':main()
