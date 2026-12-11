# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Production of the registered native Wave 70 maternal–placental–fetal assembly."""
from hashlib import sha256
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import json, os, subprocess, sys

import assembly_chart as chart
HERE=Path(__file__).resolve().parent
SYNTH=Path("C:/github/synth/target-prod/debug/synth.exe")
SYNTH_SHA="8f482ddbda9bf10644d927b88e6f6a25159f6f4ace2f8bcd087a06382a177e04"
JOB="DEV-ASSEMBLY"
PRODUCER="w70-p4-dev-assembly-maternal-fetal"
SLUG="registered-maternal-gravida-uteroplacental-amniotic-and-fetal-in-utero-spatial-assembly-skl2"
IRI=f"urn:qualia:anatomy:medical-atlas:development:assembly:{SLUG}:r2"
COPYRIGHT="Copyright (c) 2026 Timothy Charles Holborn"
LICENSE="CC BY-NC-ND 4.0"
LICENSE_IRI="https://creativecommons.org/licenses/by-nc-nd/4.0/"
RIGHTS={"copyright":COPYRIGHT,"license":LICENSE,"licenseIri":LICENSE_IRI}
HEADER=f"// {COPYRIGHT}\n// {LICENSE} {LICENSE_IRI}"
NS="https://schema.qualiadb.org/medical-atlas#"
TARGETS={
   "amnion":"in-utero-amniotic-fluid-coelomic-cavity",
   "bed":"maternal-uteroplacental-bed-chamber",
   "gastric":"fetal-thoracoabdominal-in-utero-lumen",
}
PARTS={
   "uterus_outer":"gravid-myometrium",
   "amnion_inner":"amniotic-membrane",
   "fetal_surface":"fetal-craniosomatic-wall",
   "gastric_inner":"fetal-gastric-wall",
   "maternal_blood_inner":"posterior-fundal-discoid-placental-bed",
   "umbilical_cord":"umbilical-cord",
   "abdominopelvic_wall":"maternal-abdominopelvic-myofascial-wall",
}

def pin(path):
    return {"path":path.as_posix(),"sha256":sha256(path.read_bytes()).hexdigest(),"bytes":path.stat().st_size}

def save(path,data):
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps({**RIGHTS,**data},indent=2,ensure_ascii=False)+"\n",encoding="utf8")

def native(folder,args,log=None,timeout=2400):
    folder.mkdir(parents=True,exist_ok=True)
    assert pin(SYNTH)["sha256"]==SYNTH_SHA
    env={**os.environ,"SYNTH_INPUT_ROOT":"C:/github","SYNTH_OUTPUT_ROOT":str(HERE)}
    out=subprocess.run([str(SYNTH),*map(str,args)],env=env,cwd=folder,capture_output=True,
                       encoding="utf8",timeout=timeout)
    if log: (folder/log).write_text(out.stdout+"\n"+out.stderr,encoding="utf8")
    if out.returncode: raise RuntimeError(out.stderr)
    return out.stdout

def inv(name,operation,args):
    return f'let {name}=capability.invoke("hypermedia.{operation}",{args});'

def loft(name,rings,interpolation="linear"):
    compact=json.dumps([[[round(axis,8) for axis in p] for p in ring] for ring in rings],separators=(",",":"))
    return inv(name,"manifold.loft",'{sections:'+compact+',interpolation:"'+interpolation+'",samples:2,caps:true}')

def assembly(name,parts):
    return inv(name,"manifold.sweep_assembly_profile",'{title:"'+name+'",parts:['+
               ",".join(f'{{key:"{k}",mesh:{k}}}' for k in parts)+"]}")

def source(rows,outputs):
    return "\n".join([HEADER,'requires [capability("capability.invoke")];',*rows,
                      "let mut asset={files:["+",\n".join(outputs)+"]};",""])

def encode(name,mesh,iri):
    return inv(name,"manifold.compile_10d",f'{{mesh:{mesh},entity_iri:"{iri}"}}')

def seal(name,mesh,role,res,refine=None):
    extra=",refinement_bounds:"+json.dumps(refine) if refine else ""
    return inv(name,"manifold.seal_sdf_brick_10d",
       f'{{mesh:{mesh},entity_iri:"{IRI}",wall_iri:"{IRI}#registered-life-stage-tissue",'
       f'lumen_iri:"{IRI}#{role}",resolution:{res},padding:0.004,narrow_band_voxels:4.0{extra}}}')

def geometry():
    data=chart.charts()
    rows=[]
    for key,datum in data.items():
        if key in ("amnion_inner","gastric_inner"):
            datum=list(reversed(datum))
        if key=="abdominopelvic_wall":
            datum=list(reversed(datum))
        if key=="umbilical_cord":
            datum=list(reversed(datum))
        rows.append(loft(key,datum))
    rows.append(assembly("mounted_wall",list(data)))
    return rows

def rig():
    names=[None,*PARTS.values(),*TARGETS.values(),"maternal-placental-insertion","fetal-abdominal-insertion"]
    parents=[None,0,1,2,3,1,2,0,2,5,4,5,3]
    entries=[]
    for i,name in enumerate(names):
        t=IRI if not name else IRI+"#"+name
        parent="" if i==0 else f"parent:{parents[i]},"
        entries.append(f'{{iri:"{t}",{parent}swing_twist_rad:[0,0,0,0],solver_regime:0,epistemic_tier:6,confidence_q8:185}}')
    return inv("rigged","kinetics.compile_skl2_rig","{source:sealed_region.asset,joints:["+",".join(entries)+"]}")

def produce(folder,vibe,name,inputs=()):
    folder.mkdir(parents=True,exist_ok=True)
    code=folder/"source.vibe"
    if code.exists(): assert code.read_text(encoding="utf8")==vibe
    else: code.write_text(vibe,encoding="utf8",newline="\n")
    bundle=folder/name
    out=folder/"export"
    if bundle.exists(): return out
    args=["produce","--profile","files","--quality-profile","production16","--source",code,"--out",bundle,"--export-dir",out]
    for key,kind,path in inputs: args.extend(["--input",key,kind,path])
    native(folder,args,"produce.log")
    return out

def probe(name):
    folder=HERE/name
    rows=geometry()
    outputs=[]
    for key in (*PARTS.keys(),"mounted_wall"):
        var=key if key!="mounted_wall" else "mounted_wall.mesh"
        rows.append(encode(key+"_leaf",var,IRI+"#"+key.replace("_","-")))
        outputs.append(f'{{key:"{key}.10d",resource:{key}_leaf}}')
    produce(folder,source(rows,outputs),"geometry-probe.hmc")

def field(run,key):
    folder=HERE/run/key
    rows=geometry()
    if key in ("whole","whole-neutral"):
        mesh="mounted_wall.mesh"
        outputs=[f'{{key:"{SLUG}.10d",resource:rigged.container_10d}}',
                 f'{{key:"{SLUG}.sdfb",resource:sealed_region.field}}']
        role="unassigned-mixed-compartment-control" if key=="whole-neutral" else TARGETS["amnion"]
        rows.extend([seal("sealed_region",mesh,role,56),rig()])
    else:
        part={
           "bed":("uterus_outer","maternal_blood_inner"),
           "gastric":("fetal_surface","gastric_inner"),
           "gastric-refined":("fetal_surface","gastric_inner"),
           "amnion":("uterus_outer","amnion_inner","fetal_surface","umbilical_cord"),
           "amnion-refined":("uterus_outer","amnion_inner","fetal_surface","umbilical_cord"),
           "amnion-neck-refined":("uterus_outer","amnion_inner","fetal_surface","umbilical_cord"),
           "diagnostic":tuple(chart.GROUPS),
        }[key]
        rows.append(assembly("registered_comparison",part))
        role=TARGETS.get(key.removesuffix("-refined").removesuffix("-neck"),"unassigned-mixed-compartment-control")
        res=56 if key=="diagnostic" else 48
        ref=[[-.040,.195,.010],[.002,.245,.045]] if key=="gastric-refined" else None
        if key=="amnion-refined":
            ref=[[-.170,.015,-.135],[.17,.34,.155]]
        if key=="amnion-neck-refined":
            ref=[[-.105,-.003,-.105],[.055,.110,.050]]
        rows.append(seal("sealed_region","registered_comparison.mesh",role,res,ref))
        outputs=[f'{{key:"{key}.10d",resource:sealed_region.asset}}',f'{{key:"{key}.sdfb",resource:sealed_region.field}}']
    return produce(folder,source(rows,outputs),key+".hmc")

def visual(run, directory="dissections", retract=False):
    rows=geometry()
    rows.append(loft("placental_disk",chart.registered_disk()))
    flexed=chart.registered_flexed_limbs()
    rows.extend(loft(key,rings) for key,rings in flexed.items())
    # Show the maternal wall window and uterine margin, not a false empty envelope.
    plane=-.028 if retract else .0047
    for name,key in (("myometrium_cut","uterus_outer"),("amnion_cut","amnion_inner")):
        rows.append(inv(name,"manifold.bisect_plane",
          f'{{mesh:{key},plane_origin:[{plane},0,0],plane_normal:[1,0,0],clear_outer:true,fill_cap:false}}'))
    parts=[("abdominopelvic_wall","left-myofascial-window-margin",[.58,.34,.30,1]),("myometrium_cut","uterine-wall-section",[.45,.24,.36,1]),("fetal_surface","fetus-cephalic-position",[.87,.65,.48,1]),
           ("placental_disk","posterior-placental-disc",[.72,.28,.36,1]),("umbilical_cord","cord",[.82,.80,.69,1])]
    def gallery(name,parts):
        rows.append(inv(name,"manifold.sweep_assembly_profile",'{title:"'+name+'",parts:['+
                        ",".join(f'{{key:"{key}",mesh:{mesh},color:{color},shading:"flat"}}' for mesh,key,color in parts)+"]}"))
    if retract:
        parts=parts[1:]
    supplemental=[(key,key.replace("_","-"),[.86,.61,.43,1]) for key in flexed]
    gallery("registered_dissection",[*parts,*supplemental])
    gallery("fluid_domains",[("amnion_cut","amniotic-boundary",[.36,.63,.83,1]),
                ("maternal_blood_inner","intervillous-maternal-blood",[.70,.25,.35,1]),
                ("gastric_inner","gastric-fluid",[.86,.69,.30,1]),
                ("umbilical_cord","umbilical-cord",[.83,.81,.65,1])])
    rows.append(encode("disk_leaf","placental_disk",IRI+"#posterior-fundal-discoid-placental-bed"))
    outputs=['{key:"registered-placental-disk.10d",resource:disk_leaf}']
    for variable,tag in (("registered_dissection","registered-maternal-fetal-dissection"),("fluid_domains","placed-fluid-compartments")):
        outputs.append(f'{{key:"{tag}.10d",resource:{variable}.container_10d}}')
        outputs.append(f'{{key:"{tag}.png",resource:{variable}.turntable_png}}')
    return produce(HERE/run/directory,source(rows,outputs),"dissections.hmc")


if __name__=="__main__":
    if sys.argv[1]=="fields":
        with ThreadPoolExecutor(max_workers=5) as pool:
            jobs=[pool.submit(field,sys.argv[2],k) for k in ("whole-neutral","amnion","bed","gastric-refined")]
            for job in jobs: job.result()
    elif sys.argv[1]=="visual":
        visual(*sys.argv[2:]) if len(sys.argv)==3 else visual(sys.argv[2],sys.argv[3],retract=True)
    elif sys.argv[1]=="field":
        field(*sys.argv[2:])
    else: probe(sys.argv[1])
