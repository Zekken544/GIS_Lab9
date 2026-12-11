"""Растерийн мөр өмнө зүгт, багана зүүн зүгт өснө."""
import math

DEM = [[50,48,46,44,42],[48,45,43,41,40],[46,43,40,38,37],
       [44,41,38,35,33],[42,39,36,33,30]]
CELL = 10.0
D8 = [(0,1,1),(1,1,2),(1,0,4),(1,-1,8),(0,-1,16),(-1,-1,32),(-1,0,64),(-1,1,128)]


def idw(points, x, y, p=2):
    weighted = total = 0
    for px, py, z in points:
        d = math.hypot(px-x, py-y)
        if not d:
            return z
        weight = d**(-p)
        weighted += weight*z
        total += weight
    if not total:
        raise ValueError("Түүврийн цэг хэрэгтэй.")
    return weighted/total


def window(dem, r, c):
    if not (0 < r < len(dem)-1 and 0 < c < len(dem[0])-1):
        raise ValueError("Бүтэн 3×3 цонх шаардлагатай.")
    return [dem[r+i][c+j] for i in (-1,0,1) for j in (-1,0,1)]


def gradients(dem, r, c, cell):
    if cell <= 0:
        raise ValueError("Нүдний хэмжээ эерэг байна.")
    a,b,ne,d,_,f,g,h,i = window(dem,r,c)
    return (ne+2*f+i-a-2*d-g)/(8*cell), (g+2*h+i-a-2*b-ne)/(8*cell)


def slope(dem, r, c, cell):
    magnitude = math.hypot(*gradients(dem,r,c,cell))
    return 100*magnitude, math.degrees(math.atan(magnitude))


def aspect(dem, r, c, cell):
    dx,dy = gradients(dem,r,c,cell)
    return math.degrees(math.atan2(-dx,dy))%360 if dx or dy else -1


def hillshade(dem, r, c, cell, azimuth=315, altitude=45):
    s = math.radians(slope(dem,r,c,cell)[1])
    a = math.radians(aspect(dem,r,c,cell)-azimuth)
    h = math.radians(altitude)
    return round(255*max(0,math.sin(h)*math.cos(s)+math.cos(h)*math.sin(s)*math.cos(a)))


def neighbours(dem,r,c):
    for dr,dc,code in D8:
        if 0 <= r+dr < len(dem) and 0 <= c+dc < len(dem[0]):
            yield r+dr,c+dc,code,math.hypot(dr,dc)


def flow_direction(dem,cell):
    if cell <= 0:
        raise ValueError("Нүдний хэмжээ эерэг байна.")
    fd = [[0]*len(row) for row in dem]
    for r,row in enumerate(dem):
        for c,z in enumerate(row):
            best = 0
            for rr,cc,code,length in neighbours(dem,r,c):
                drop = (z-dem[rr][cc])/(cell*length)
                if drop > best:
                    best, fd[r][c] = drop, code
    return fd


def find_sinks(dem):
    return [(r,c) for r in range(1,len(dem)-1) for c in range(1,len(dem[0])-1)
            if all(dem[rr][cc] > dem[r][c] for rr,cc,_,_ in neighbours(dem,r,c))]


def flow_accumulation(fd):
    steps = {code:(dr,dc) for dr,dc,code in D8}
    counts = [[0]*len(row) for row in fd]
    for start,row in enumerate(fd):
        for column in range(len(row)):
            r,c = start,column
            seen = set()
            while fd[r][c]:
                if (r,c) in seen:
                    raise ValueError("Урсацын чиглэлд цикл байна.")
                seen.add((r,c))
                dr,dc = steps[fd[r][c]]
                r,c = r+dr,c+dc
                if not (0 <= r < len(fd) and 0 <= c < len(fd[0])):
                    break
                counts[r][c] += 1
    return counts


def in_circumcircle(a,b,c,p):
    """a,b,c нь цагийн зүүний эсрэг эрэмбэтэй. Тойрог дээрх цэгт False."""
    ax,ay = a[0]-p[0],a[1]-p[1]
    bx,by = b[0]-p[0],b[1]-p[1]
    cx,cy = c[0]-p[0],c[1]-p[1]
    return ((ax*ax+ay*ay)*(bx*cy-cx*by) - (bx*bx+by*by)*(ax*cy-cx*ay)
            + (cx*cx+cy*cy)*(ax*by-bx*ay)) > 0


if __name__ == "__main__":
    pts = [(0,0,10),(10,0,20),(0,10,30)]
    assert math.isclose(idw(pts,5,5),20) and idw(pts,0,0)==10
    print("IDW (2,2):",[(p,round(idw(pts,2,2,p),3)) for p in (1,2,4)])
    assert gradients(DEM,2,2,CELL)==(-.25,-.25)
    for r,c in [(2,2),(3,3)]:
        print((r,c),"Налуу (%, °):",slope(DEM,r,c,CELL),"Зүг:",aspect(DEM,r,c,CELL))
    assert aspect(DEM,2,2,CELL)==135 and aspect([row[::-1] for row in DEM],2,2,CELL)==225
    assert aspect([[4]*3 for _ in range(3)],1,1,CELL)==-1
    print("Нүд 30 м:",slope(DEM,2,2,30),"Сүүдэр:",hillshade(DEM,2,2,CELL))
    fd = flow_direction(DEM,CELL)
    acc = flow_accumulation(fd)
    assert fd == [[2,2,2,4,4],[2,2,2,4,4],[2,2,2,2,4],[2,2,2,2,4],[1,1,1,1,0]]
    assert acc == [[0,0,0,0,0],[0,1,1,2,1],[0,1,2,5,2],[0,1,2,3,9],[0,2,5,9,24]]
    altered = [row[:] for row in DEM]
    altered[2][2] = 34
    assert find_sinks(DEM)==[] and find_sinks(altered)==[(2,2)] and flow_direction(altered,CELL)[2][2]==0
    print("Голын нүд (хуримтлал ≥5):",[(r,c) for r in range(5) for c in range(5) if acc[r][c]>=5])
    a,b,c,d = (0,0),(6,0),(6,2),(0,2)
    assert in_circumcircle((0,0),(4,0),(0,4),(1,1))
    assert not in_circumcircle((0,0),(4,0),(0,4),(5,5))
    assert not any(in_circumcircle(*q) for q in [(a,b,c,d),(a,c,d,b),(a,b,d,c),(b,c,d,a)])
    print("AC, BD диагональ хоёулаа Делонегийн нөхцөл хангана.")
