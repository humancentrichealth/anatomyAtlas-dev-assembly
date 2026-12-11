# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
from math import hypot
from bisect import bisect_right
import assembly_chart as c

def clearance(chart,point):
    s=sorted(chart,key=lambda d:d[0][1])
    x,y,z=point
    ys=[v[0][1] for v in s]
    j=bisect_right(ys,y)-1
    if j<0:return y-ys[0]
    if j>=len(s)-1:return ys[-1]-y
    t=(y-ys[j])/(ys[j+1]-ys[j])
    p=[[(1-t)*a[i]+t*b[i] for i in (0,2)] for a,b in zip(s[j],s[j+1])]
    dist=float("inf")
    count=0
    for a,b in zip(p,p[1:]+p[:1]):
        vx,vz=b[0]-a[0],b[1]-a[1]
        dx,dz=x-a[0],z-a[1]
        local=max(0,min(1,(dx*vx+dz*vz)/(vx*vx+vz*vz)))
        dist=min(dist,hypot(dx-vx*local,dz-vz*local))
        if (a[1]>z)!=(b[1]>z) and x<vx*(z-a[1])/vz+a[0]: count+=1
    return dist if count%2 else -dist

RELATIONS=(
    ("amnion_inner","uterus_outer",1),
    ("fetal_surface","amnion_inner",1),
    ("gastric_inner","fetal_surface",1),
    ("maternal_blood_inner","uterus_outer",1),
    ("maternal_blood_inner","amnion_inner",-1),
    ("umbilical_cord","amnion_inner",1),
    ("umbilical_cord","fetal_surface",-1),
    ("abdominopelvic_wall","uterus_outer",-1),
)

if __name__=="__main__":
    r=c.charts()
    for inner,other,predicate in RELATIONS:
        d=[(clearance(r[other],x)*predicate,tuple(round(i,5) for i in x),j) for j,ring in enumerate(r[inner]) for x in ring]
        print(inner,other,'min',min(d),'under .0',len([v for v in d if v[0]<0]),'bad rings',
              sorted({v[2] for v in d if v[0]<0}),flush=True)
    for key,p in (('amnion_inner',c.INSERTION_SEAT),('fetal_surface',c.UMBILICAL_SEAT)):
        print('seat',key,p,clearance(r[key],p),flush=True)
