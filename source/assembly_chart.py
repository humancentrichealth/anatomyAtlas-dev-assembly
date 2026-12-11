# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Registered late-gestational teaching chart for maternal and fetal mount geometry."""
from importlib.util import spec_from_file_location,module_from_spec
from math import cos, sin, pi, exp, sqrt
from pathlib import Path
import json

HERE=Path(__file__).resolve().parent
SYNTH=HERE.parent.parent
MOTHER_SOURCE=SYNTH/"anatomy-wave62/maternal-gravid-uterus-r2/canonical/stages/t3/source.vibe"
FETUS_SOURCE=SYNTH/"anatomy-wave67/fetal-late-ga28-ga40-r2/profiles.py"
PLACENTA_SOURCE=Path("C:/github/anatomy/working/medical-atlas/production-wave-02/placenta/candidate-r1/placenta/source.vibe")
FETUS_WOMB_CENTRE=(0.,.222,.033)
MOTHER_SCALE=(1.21,1.47,1.78)
PLACENTA_BED=(.047,.184,-.106)
BED_ANCHORS=((.028,.176,-.108),(.045,.184,-.109),(.062,.193,-.106))
AMNION_ANCHORS=((-0.065,.125,0.),(.069,.144,.0),(.078,.225,.020))
GASTRIC_ANCHORS=((-0.018,.210,.027),(-.018,.222,.027),(-.016,.233,.025))
UMBILICAL_SEAT=(0.,.229,.0558)
INSERTION_SEAT=(.047,.184,-.0582)
GROUPS=("abdominopelvic_wall","uterus_outer","amnion_inner","fetal_surface","gastric_inner",
        "maternal_blood_inner","umbilical_cord")

def original_maternal(key):
    original=MOTHER_SOURCE.read_text(encoding="utf8").split("let "+key+" =",1)[1]
    begin=original.index("sections: [")+len("sections: [")
    return json.loads("["+original[begin:original.index("    ],",begin)]+"]")

def load_fetus():
    spec=spec_from_file_location("wave67_fetal_profiles",FETUS_SOURCE)
    mod=module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod.dimensions(34)[0]

def angles(count=48):
    return [2*pi*k/count for k in range(count)]

def y_loft(rows,n=48):
    return [[[x+rx*cos(t),y,z+rz*sin(t)] for t in angles(n)] for y,x,z,rx,rz in rows]

def z_loft(rows,n=48):
    return [[[x+rx*cos(t),y+ry*sin(t),z] for t in angles(n)] for z,x,y,rx,ry in rows]

def maternal_rings(name):
    data=original_maternal("envelope" if name=="uterus_outer" else "gravid_cutter")
    rows=[]
    for ring in data:
        out=[]
        mid_x=sum(p[0] for p in ring)/len(ring)*MOTHER_SCALE[0]
        mid_z=sum(p[2] for p in ring)/len(ring)*MOTHER_SCALE[2]
        for x,y,z in ring:
            x,y,z=(q*s for q,s in zip((x,y,z),MOTHER_SCALE))
            # Posterior placental footprint integrated with the native uterine wall.
            # The wall bulges around its true implant and leaves the amniotic membrane anterior to it.
            rr=((x-.037)/.098)**2+((y-.181)/.070)**2
            side=max(0.,min(1.,(-z-.035)/.041))
            gain=exp(-rr**2)*side
            if name=="uterus_outer":
                z-=.037*gain
                low=exp(-((y-.024)/.039)**2)
                x+=.005*low*(1 if x>.006 else -1)
                z+=.003*low*(1 if z>0. else -1)
                dx,dz=x-mid_x,z-mid_z
                radial=sqrt(dx*dx+dz*dz)
                dx,dz=dx/radial,dz/radial
                latpost=max(0,-dx)*max(0,-dz)
                support=(.008+.020*latpost)*exp(-((y-.067)/.044)**4)
                x+=support*dx
                z+=support*dz
                z+=.008 if z>.045 else 0.
            else:
                z+=.026*gain
                x*=.955
            out.append([x,y,z])
        rows.append(out)
    return rows

def fetus_rings():
    data=load_fetus()
    body=data["external_craniosomatic_contour"]
    out=[]
    for ring in body:
        section=[]
        for x,y,z in ring:
            # Gentle teaching flexion mapped onto the original closed craniosomatic outline.
            theta_weight=max(0.,(z-.004)/max(.018,max(q[2] for q in ring)-.004))
            side_weight=exp(-((abs(x)-.034)/.016)**2)
            folded_arm=.010*exp(-((y-.020)/.031)**2)*theta_weight*side_weight
            folded_thigh=.015*exp(-((y+.050)/.028)**2)*theta_weight*side_weight
            flex=.014*exp(-((y+.068)/.039)**2)
            section.append([-x*.88,.222-.72*y,.023+.83*z+folded_arm+folded_thigh+flex])
        out.append(section)
    return out

def tissue_sector():
    # The left myofascial crop follows the iliac-to-lateral abdominal arc.
    # A shaped anteromedial margin leaves a large fundal teaching window.
    rows=[]
    for index in range(43):
        u=index/42
        t=-.33+2.14*u
        envelope=.025+.975*sin(pi*u)**.84
        centre_y=.116+.037*sin(t)+.026*cos(2*t)
        half_height=.105*envelope
        half_thickness=.002+.008*envelope
        contour=[]
        for p in angles(24):
            y=centre_y+half_height*sin(p)
            radial=half_thickness*cos(p)
            rx=.200+radial+.004*sin(t)**2-.012*sin(p)**2*envelope
            rz=.165+radial+.006*sin(t)**2-.010*sin(p)**2*envelope
            contour.append([rx*cos(t),y,.018+rz*sin(t)])
        rows.append(contour)
    return rows


def gastric():
    # The large proximal gastric bubble tapers into an oblique antrum. Short cardial/pyloric
    # closes are the teaching crop limits of the fluid sample, not anatomical occlusions.
    rings=y_loft([
      (.200,-.016,.028,.003,.003),(.206,-.018,.027,.010,.009),
      (.213,-.019,.027,.014,.011),(.220,-.019,.027,.015,.011),
      (.228,-.017,.025,.014,.010),(.234,-.014,.024,.011,.008),
      (.239,-.010,.024,.006,.005),(.242,-.008,.025,.002,.002),
    ])
    return [[[.88*(x+.018)-.016,y,.90*(z-.027)+.027] for x,y,z in ring] for ring in rings]


def blood():
    # Placental inter-villous blood sampled within the actual thickened posterior discoid bed.
    rings=z_loft([
      (-.133,.049,.178,.008,.008),(-.130,.048,.181,.030,.021),
      (-.125,.046,.184,.048,.034),(-.118,.043,.184,.054,.041),
      (-.110,.044,.184,.053,.040),(-.102,.046,.183,.046,.036),
      (-.095,.049,.181,.035,.027),(-.091,.051,.178,.016,.014),
      (-.090,.051,.178,.003,.003),
    ])
    return [[[.047+.83*(x-.047)+.012,y,z] for x,y,z in ring] for ring in rings]


def cross(a,b):
    return [a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]

def unit(v):
    length=sqrt(sum(q*q for q in v))
    return [q/length for q in v]

CORD_NODES=[
  INSERTION_SEAT,(.048,.184,-.042),(.065,.162,-.029),(.080,.141,-.010),
  (.084,.144,.017),(.075,.162,.041),(.058,.187,.053),(.040,.213,.057),(.027,.224,.063),
  (.013,.229,.066),(.004,.229,.062),UMBILICAL_SEAT]

def surface_z(rings,x,y,side):
    from bisect import bisect_right
    s=sorted(rings,key=lambda r:r[0][1])
    values=[r[0][1] for r in s]
    index=bisect_right(values,y)-1
    t=(y-values[index])/(values[index+1]-values[index])
    profile=[((1-t)*p[0]+t*q[0],(1-t)*p[2]+t*q[2]) for p,q in zip(s[index],s[index+1])]
    hits=[]
    for (a,b),(u,v) in zip(profile,profile[1:]+profile[:1]):
        if (a<=x<u) or (u<=x<a): hits.append(b+(v-b)*(x-a)/(u-a))
    return min(hits) if side<0 else max(hits)

def cord():
    # Select the tangent frame from the common chart so both endpoints are directly measured.
    out=[]
    basis=None
    for k,center in enumerate(CORD_NODES):
        a=CORD_NODES[max(k-1,0)]
        b=CORD_NODES[min(k+1,len(CORD_NODES)-1)]
        axis=unit([q-p for p,q in zip(a,b)])
        if basis is None: basis=unit(cross(axis,(0,1,0)))
        dot=sum(a*b for a,b in zip(basis,axis))
        i=unit([a-dot*b for a,b in zip(basis,axis)])
        j=cross(axis,i)
        basis=i
        steps_from_end=len(CORD_NODES)-1-k
        r=.0042 if k==0 else (.0035 if steps_from_end<=2 else .0072)
        ring=[[o+r*(cos(t)*u+sin(t)*v) for o,u,v in zip(center,i,j)] for t in angles(36)]
        if k in (0,len(CORD_NODES)-1):
            boundary=maternal_rings("amnion_inner") if k==0 else fetus_rings()
            side=-1 if k==0 else 1
            ring=[[x,y,surface_z(boundary,x,y,side)+.00085] for x,y,z in ring]
        out.append(ring)
    return out

def charts():
    return {"uterus_outer":maternal_rings("uterus_outer"),"amnion_inner":maternal_rings("amnion_inner"),
            "fetal_surface":fetus_rings(),"gastric_inner":gastric(),"maternal_blood_inner":blood(),
            "umbilical_cord":cord(),"abdominopelvic_wall":tissue_sector()}

def registered_disk():
    original=PLACENTA_SOURCE.read_text(encoding="utf8")
    bounds=original.split("sections:[",1)[1].split("], interpolation",1)[0]
    stations=json.loads("["+bounds+"]")
    maternal=maternal_rings("uterus_outer")
    amniotic=maternal_rings("amnion_inner")
    merged=[]
    for station in stations:
        ring=[]
        for x,y,z in station:
            X=.041+.0078*x
            Y=.181-.0073*z
            deepest=surface_z(maternal,X,Y,-1)
            chorionic=surface_z(amniotic,X,Y,-1)
            coordinate=(y+1.14)/(1.403+1.14)
            depth=0.22+.78*coordinate
            ring.append([X,Y,(1-depth)*deepest+depth*chorionic])
        merged.append(ring)
    return merged

def registered_flexed_limbs():
    records=load_fetus()
    outputs={}
    for name,rings in records.items():
        if not ("flexed_arm" in name or "flexed_leg" in name): continue
        calf="flexed_leg" in name
        new=[]
        side=1 if name.startswith("right") else -1
        for index,ring in enumerate(rings):
            t=index/(len(rings)-1)
            ease=sin(pi*t) if calf else sin(pi*(.07+.93*t))
            width=(.026 if calf else .022)*ease
            forward=(.029 if calf else .025)*ease
            new.append([[-x*(.85 if not calf else .72)+side*width,.219-.70*y,.020+.74*z+forward]
                        for x,y,z in ring])
        outputs[name]=new
    return outputs
