"""Finite-field exact nonzero-minor certificates for Q(sqrt5) matrices."""
from .exact import q5_to_mod


def pivot_rows_mod(columns, column_indices, p=101, root=45):
    """Return independent row indices of matrix restricted to selected columns."""
    nrows=len(columns[0]); ncols=len(column_indices)
    # Perform row-pivoting on the transposed matrix, whose columns are original rows.
    matrix=[[q5_to_mod(columns[col][row],p,root) for row in range(nrows)] for col in column_indices]
    pivots=[]; r=0
    for c in range(nrows):
        target=next((i for i in range(r,ncols) if matrix[i][c]),None)
        if target is None: continue
        matrix[r],matrix[target]=matrix[target],matrix[r]
        inv=pow(matrix[r][c],-1,p)
        for col in range(c,nrows): matrix[r][col]=matrix[r][col]*inv%p
        for j in range(r+1,ncols):
            f=matrix[j][c]
            if f:
                for col in range(c,nrows): matrix[j][col]=(matrix[j][col]-f*matrix[r][col])%p
        pivots.append(c)
        r+=1
        if r==ncols: break
    return pivots


def determinant_mod(columns, row_indices, column_indices, p=101, root=45):
    if len(row_indices)!=len(column_indices): raise ValueError('Minor must be square')
    n=len(row_indices)
    a=[[q5_to_mod(columns[j][i],p,root) for j in column_indices] for i in row_indices]
    det=1
    for j in range(n):
        pivot=next((i for i in range(j,n) if a[i][j]),None)
        if pivot is None: return 0
        if pivot!=j:
            a[j],a[pivot]=a[pivot],a[j]
            det=-det
        v=a[j][j]; det=det*v%p
        inv=pow(v,-1,p)
        for i in range(j+1,n):
            fac=a[i][j]*inv%p
            if fac:
                for k in range(j,n): a[i][k]=(a[i][k]-fac*a[j][k])%p
    return det%p


def certify_rank(columns, column_indices, p=101, root=45):
    rows=pivot_rows_mod(columns,column_indices,p,root)
    determinant=determinant_mod(columns,rows,column_indices,p,root)
    return {'field': f'F_{p}', 'sqrt5_root_mod_p':root,
            'row_indices':rows,'column_indices':list(column_indices),
            'minor_determinant_mod_p':determinant,
            'nonzero_minor':determinant!=0}
