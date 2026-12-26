"""The Bell coefficients as stated in the proposal."""
from geometry import G,dis

C=33588

def coeff(X,Y,a,b):
    i,r = a
    j,s = b
    if X==Y=='F':
        return -C
    if not G[r][s]:
        return -2*C if X==Y=='P' else -C
    if X!=Y:
        return 1244 if dis[i][j] else 0
    if r==s:
        return -369
    return 3732 if dis[i][j] else -3528

