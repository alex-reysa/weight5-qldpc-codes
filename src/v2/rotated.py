"""One logical rotated planar patch; (x,y) corners indexed in row-major order."""
def patch(d):
    x=[];z=[]
    for j in range(d+1):
        for i in range(d+1):
            check=sorted(v*d+u for u in (i-1,i) for v in (j-1,j) if 0<=u<d and 0<=v<d)
            if (i+j)%2 and 0<i<d:x.append(check)
            if not (i+j)%2 and 0<j<d:z.append(check)
    assert len(x)+len(z)==d*d-1
    return x,z
