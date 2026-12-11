# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
from collections import deque, defaultdict
from importlib.util import spec_from_file_location,module_from_spec
from itertools import product
from math import hypot,dist
from struct import unpack_from
from pathlib import Path
import re, json, os, subprocess, sys
import author as a
import assembly_chart as chart

ROOT=a.HERE.parent.parent

def load_as(name,path):
    spec=spec_from_file_location(name,path)
    module=module_from_spec(spec)
    spec.loader.exec_module(module)
    return module

GOLD=load_as("gold_member_verification",ROOT/"anatomy-wave62/adult-female-frame-r1/author.py")
FIELD=load_as("gold_signed_tetrahedra",ROOT/"anatomy-wave67/found-field-topology-r2/author.py")
CROSS=load_as("late_fetal_crossings",ROOT/"anatomy-wave67/fetal-late-ga28-ga40-r2/crossings.py")
RIGHT=a.RIGHTS
TEST_ROWS={
    "midsagittal-maternal-fetal-assembly":("amnion",[1,0,0,0],
        "Exact maternal midsagittal amniotic-fluid cut with posed fetal resection"),
    "coronal-posterior-offset-uteroplacental-fetal-axis":("bed",[0,0,1,.110],
        "Coronal offset 110 mm posterior to the maternal chart origin, through the posterior placental blood-space sample"),
    "axial-umbilical-placental-insertion":("gastric",[0,1,0,-.229],
        "Exact axial section at the fetal umbilical insertion level showing the regionally isolated gastric-fluid cap"),
}
CONTROL_ROWS={
    "exact-coronal-uteroplacental-fetal-axis":[0,0,1,0],
    "exact-axial-umbilical-placental-insertion":[0,1,0,-.229],
    "exact-midsagittal-maternal-fetal-assembly":[1,0,0,0],
}
ROSTER={
    "midsagittal-maternal-fetal-assembly":"midsagittal-maternal-fetal-assembly",
    "coronal-posterior-offset-uteroplacental-fetal-axis":"coronal-uteroplacental-fetal-axis",
    "axial-umbilical-placental-insertion":"axial-umbilical-placental-insertion",
}
ALT_SIZE={ "amnion":.004, "bed":.004, "gastric":.004 }
SCOPE="Late-gestational cephalic fetal teaching assembly in a common metre chart. It includes the maternal myofascial wall cut window, gravid uterus and amniotic membrane, posterior discoid placental tissue, apposed umbilical cord and three spatially distinct fluid domains."
OPEN_SCOPE="Specimen fitting, clinical and visitor admission, detailed villous perfusion and maternal spiral inlets, separate umbilical vessel flow, fused cord insertions, longitudinal growth calibration and individual limb motion remain open. The fetal fluid lumen is a gastric bubble and the maternal sample is a resolved placental intervillous blood compartment."
ORIGINALS=[
    chart.MOTHER_SOURCE,chart.FETUS_SOURCE,chart.PLACENTA_SOURCE,
    ROOT/"anatomy-wave62/maternal-gravid-uterus-r2/producer-handoff.json",
    ROOT/"anatomy-wave67/fetal-late-ga28-ga40-r2/producer-handoff.json",
    ROOT/"anatomy-wave69/dev-term-placenta-cord-r2/producer-handoff.json",
    ROOT/"anatomy-wave65/dev-placental-villus-r2/producer-handoff.json",
]

def clean_write(folder,name,value):
    path=folder/name
    path.parent.mkdir(parents=True,exist_ok=True)
    if path.exists(): assert path.read_text(encoding="utf8")==value
    else: path.write_text(value,encoding="utf8",newline="\n")
    return path

def signed_region_grid(lattice,anchors):
    origin,pitch,size,level,distance=lattice
    coords={key:tuple(round((a-b)/s) for a,b,s in zip(point,origin,pitch)) for key,point in anchors.items()}
    steps=[tuple(sgn*x for x in vec) for vec in product((0,1),repeat=3) if any(vec) for sgn in (-1,1)]
    groups=[]
    seen=set()
    for name,start in coords.items():
        if distance(start)<=0:
            groups.append({"seed":name,"positive":False,"distanceM":distance(start),"anchors":[],"nodes":0})
            continue
        if start in seen: continue
        open_set=deque([start])
        found={start}
        exterior=False
        while open_set:
            xyz=open_set.popleft()
            exterior|=any(a in (0,b-1) for a,b in zip(xyz,size))
            for delta in steps:
                p=tuple(a+b for a,b in zip(xyz,delta))
                if p not in found and all(0<=a<b for a,b in zip(p,size)) and distance(p)>0:
                    found.add(p)
                    open_set.append(p)
        seen.update(found)
        groups.append({"seed":name,"positive":True,"exterior":bool(exterior),"nodes":len(found),
                       "anchors":sorted(k for k,v in coords.items() if v in found),"distanceM":distance(start)})
    return {"effectiveShape":size,"pitchM":pitch,"refinement":level,"positiveRegions":groups}

def probes():
    return {
      family:{f"{family}-{i+1}":p for i,p in enumerate(positions)}
      for family,positions in (("amnion",chart.AMNION_ANCHORS),("bed",chart.BED_ANCHORS),("gastric",chart.GASTRIC_ANCHORS))
    }

def locate(run, amnion="amnion-refined", typed_run=None):
    typed_run=typed_run or run
    main=run/"whole-neutral/export"
    files={"whole":main/f"{a.SLUG}.10d","amnion":typed_run/amnion/"export"/(amnion+".10d"),
           "bed":typed_run/"bed/export/bed.10d","gastric":typed_run/"gastric-refined/export/gastric-refined.10d"}
    for k,path in files.items(): assert path.exists(),(k,path)
    return files

def cuts(run,files):
    folder=run/("cuts-"+files["amnion"].stem)
    rows=[]
    output=[]
    for i,(key,(role,plane,_)) in enumerate(TEST_ROWS.items()):
        rows.append(a.inv(f"cut_{i}","manifold.configure_interactive_cutaway",
                          '{source:'+json.dumps(role)+',plane_abcd:'+json.dumps(plane)+'}'))
        output.append(f'{{key:"sections/{key}.json",resource:cut_{i}.descriptor}}')
    for i,(key,plane) in enumerate(CONTROL_ROWS.items()):
        rows.append(a.inv(f"diagnosis_{i}","manifold.configure_interactive_cutaway",
                          '{source:"whole",plane_abcd:'+json.dumps(plane)+'}'))
        output.append(f'{{key:"diagnostics/{key}.json",resource:diagnosis_{i}.descriptor}}')
    return a.produce(folder,a.source(rows,output),"sections-and-controls.hmc",
              [(key,"10d",path) for key,path in files.items()])

def canonical_faces(path):
    x,f=GOLD.decode_geometry(path)
    return x,f

def field_section(path,key):
    raw=path.read_bytes()
    start,count=unpack_from("<II",raw,56)
    for i in range(count):
        row=start+24*i
        offset,size=unpack_from("<II",raw,row+4)
        if raw[row]==key: return raw[offset:offset+size]
    raise KeyError(key)

def registration_evidence(run, files, probe):
    whole_vertices,_=canonical_faces(files["whole"])
    tolerance=.000018
    bins=defaultdict(list)
    voxel=lambda p:tuple(round(v/tolerance) for v in p)
    for vertex in set(whole_vertices): bins[voxel(vertex)].append(vertex)
    offsets=list(product((-1,0,1),repeat=3))
    source_match={}
    for key,file in files.items():
        if key=="whole": continue
        pts,_=canonical_faces(file)
        offsets_measured=[]
        for point in set(pts):
            cell=voxel(point)
            candidates=[other for shift in offsets for other in bins.get(tuple(x+d for x,d in zip(cell,shift)),())]
            nearest=min((dist(point,o) for o in candidates),default=1.)
            assert nearest<tolerance,(key,point,nearest)
            offsets_measured.append(nearest)
        source_match[key]={"tested":len(offsets_measured),"maxVertexDeltaM":max(offsets_measured),"toleranceM":tolerance}
    disk=run/"dissections/export/registered-placental-disk.10d"
    disk_vertices,disk_faces=canonical_faces(disk)
    axes=list(zip(*disk_vertices))
    bounds=[[min(level),max(level)] for level in axes]
    from chart_clearance import clearance
    chart_data=chart.charts()
    anchors={}
    for name,index,host in (("placental",0,"amnion_inner"),("fetal",-1,"fetal_surface")):
        ring=chart_data["umbilical_cord"][index]
        gaps=[abs(clearance(chart_data[host],p)) for p in ring]
        anchors[name]={"ringPoints":len(ring),"radialChartAppositionGapM":[min(gaps),max(gaps)],
                       "mountIsFused":False,"centreM":[sum(p[k] for p in ring)/len(ring) for k in range(3)]}
    # Plate depth is analytically registered between both surfaces from which its native chart was derived.
    inner=chart_data["amnion_inner"]
    outer=chart_data["uterus_outer"]
    footprint=[]
    for vertex in disk_vertices:
        x,y,z=vertex
        outer_z=chart.surface_z(outer,x,y,-1)
        inner_z=chart.surface_z(inner,x,y,-1)
        footprint.append({"behindChorionicWallM":inner_z-z,"fromOuterMyometriumM":z-outer_z})
    assert min(row["fromOuterMyometriumM"] for row in footprint)>0
    assert min(row["behindChorionicWallM"] for row in footprint)>-.001
    def contained(point,mesh):
        pts,faces=mesh
        cross=chart.cross
        direction=(1.,.347,.229)
        dot=lambda a,b:sum(x*y for x,y in zip(a,b))
        hits=0
        for tri in faces:
            q,r,s=(pts[i] for i in tri)
            r=[x-y for x,y in zip(r,q)]
            s=[x-y for x,y in zip(s,q)]
            h=cross(direction,s)
            d=dot(r,h)
            if abs(d)<1e-12: continue
            v=[x-y for x,y in zip(point,q)]
            u=dot(v,h)/d
            if not 0<=u<=1: continue
            w=cross(v,r)
            t=dot(direction,w)/d
            if 0<=t and u+t<=1 and dot(s,w)/d>0: hits+=1
        return bool(hits%2)
    fluid_anchors={f"intervillous-{i+1}":p for i,p in enumerate(chart.BED_ANCHORS)}
    fluid_check={k:contained(p,(disk_vertices,disk_faces)) for k,p in fluid_anchors.items()}
    assert all(fluid_check.values()),(fluid_check,bounds)
    body=canonical_faces(probe/"fetal_surface.10d")
    gastric_anchors={f"gastric-{i+1}":p for i,p in enumerate(chart.GASTRIC_ANCHORS)}
    gastric_checks={k:contained(p,body) for k,p in gastric_anchors.items()}
    assert all(gastric_checks.values())
    return {"sourceMatches":source_match,"cordApposition":anchors,
            "placentalDisk":{"native":a.pin(disk),"sourceChart":a.pin(chart.PLACENTA_SOURCE),
                "projectionScope":"Three-axis chart AABB includes curvature of the registered disk. The tissue and intervillous sample are enlarged in depth to resolve distinct native signed domains, with no clinical morphometry claim.",
                "dimensionsM":[hi-lo for lo,hi in bounds],"hostSurfaceBoundsM":{
                     "minClearanceBehindChorionicBoundary":min(r["behindChorionicWallM"] for r in footprint),
                     "minDistanceFromOuterMyometrium":min(r["fromOuterMyometriumM"] for r in footprint)},
                "mountedAsIntrinsicSharedTissueRegion":True,"intervillousAnchorInsideNativeDisk":fluid_check},
            "gastricAnchorInsideNativeFetalSurface":gastric_checks}

def qhash(iri):
    result=0xcbf29ce484222325
    for byte in iri.encode("utf8"):
        result=((result^byte)*0x100000001b3)&((1<<64)-1)
    return result&((1<<60)-1)

def rig_mounts(raw):
    names=[None,*a.PARTS.values(),*a.TARGETS.values(),"maternal-placental-insertion","fetal-abdominal-insertion"]
    parents=[65535,0,1,2,3,1,2,0,2,5,4,5,3]
    rows=[]
    for index,(name,parent) in enumerate(zip(names,parents)):
        semantic=a.IRI if name is None else a.IRI+"#"+name
        record_id,anchor=unpack_from("<QH",raw,32+64*index)
        assert (record_id,anchor)==(qhash(semantic),parent)
        rows.append({"iri":semantic,"parentIndex":anchor})
    return rows

def geometry_review(run,files,section_root,preview_probe):
    a.HERE.joinpath("canonical").mkdir(exist_ok=True)
    whole=files["whole"]
    mesh=canonical_faces(whole)
    topology=GOLD.inspect_leaf(whole)
    assert topology["meshTriangles"]>=4500 and topology["hasHolo"] and topology["hasCbld"] and topology["hasSkl2"] and topology["hasSdfb"]
    assert not any(topology[key] for key in ("boundaryEdges","nonmanifoldEdges","unbalancedEdges","degenerateFaces"))
    assert sum(row["signedSixVolumeQuantized"]<0 for row in topology["shells"])==3
    screen=CROSS.surface_pair_screen(*mesh)
    assert screen["crossingPairs"]==0,screen
    loc={}
    for key,path in files.items():
        field=path.with_suffix(".sdfb")
        assert field_section(path,24)==field.read_bytes()
        group=probes()
        points={key:p for d in group.values() for key,p in d.items()} if key=="whole" else group[key]
        loc[key]={"file":a.pin(field),"components":signed_region_grid(FIELD.field_lattice(field),points)}
    for key,row in loc.items():
        regions=row["components"]["positiveRegions"]
        expected=probes() if key=="whole" else {key:probes()[key]}
        assert len(regions)==len(expected), (key,regions)
        assert {tuple(sorted(v)) for v in expected.values()}=={tuple(region["anchors"]) for region in regions},(key,regions)
        assert all(region["positive"] and not region["exterior"] for region in regions),(key,regions)
    cuts_readback={}
    for tag,(role,plane,label) in TEST_ROWS.items():
        path=section_root/"sections"/f"{tag}.json"
        data=json.loads(path.read_text(encoding="utf8"))
        pick={g["iri"] for g in data["pick_groups"] if g["surface_region"]==2}
        wall={g["iri"] for g in data["pick_groups"] if g["surface_region"]==1}
        assert pick=={a.IRI+"#"+a.TARGETS[role]} and wall=={a.IRI+"#registered-life-stage-tissue"}
        assert data["source_sha256"]==a.pin(files[role])["sha256"] and tuple(data["plane_abcd"])==tuple(plane)
        assert data["cut_wall_triangles"]>=200 and data["lumen_triangles"]>=350,(tag,data["cut_wall_triangles"],data["lumen_triangles"])
        signed=FIELD.native_plane_apertures(FIELD.field_lattice(files[role].with_suffix(".sdfb")),plane)
        assert signed and max(p["areaMm2"] for p in signed)>10.
        cuts_readback[tag]={"roster":ROSTER[tag],"label":label,"typedLumen":next(iter(pick)),"typedWall":next(iter(wall)),
              "planeABCD":plane,"source":a.pin(files[role]),"descriptor":a.pin(path),"wallTriangles":data["cut_wall_triangles"],
              "lumenTriangles":data["lumen_triangles"],"nativeSignedAreasMm2":signed}
    controls={}
    whole_lattice=FIELD.field_lattice(whole.with_suffix(".sdfb"))
    for tag,plane in CONTROL_ROWS.items():
        path=section_root/"diagnostics"/f"{tag}.json"
        data=json.loads(path.read_text(encoding="utf8"))
        assert data["source_sha256"]==a.pin(whole)["sha256"] and tuple(data["plane_abcd"])==tuple(plane)
        pick={g["iri"] for g in data["pick_groups"] if g["surface_region"]==2}
        assert pick=={a.IRI+"#unassigned-mixed-compartment-control"} or not pick
        controls[tag]={"planeABCD":plane,"source":a.pin(whole),"descriptor":a.pin(path),"acceptedForRoster":False,
                       "wallTriangles":data["cut_wall_triangles"],"neutralPositiveTriangles":data["lumen_triangles"],
                       "nativeSignedAreasMm2":FIELD.native_plane_apertures(whole_lattice,plane)}
    rig=field_section(whole,16)
    assert rig[:4]==b"SKL2" and unpack_from("<H",rig,4)[0]==2
    rig_count=unpack_from("<H",rig,8)[0]
    assert rig_count>=13 and all((a.IRI+"#"+k).encode() in whole.read_bytes() for k in a.TARGETS.values())
    return {"scope":SCOPE,"openScope":OPEN_SCOPE,"geometry":topology,"properTriangleScreen":screen,
       "registration":registration_evidence(run,files,preview_probe),
       "selectedSections":cuts_readback,"exactControls":controls,"nativeFields":loc,"verifiedSkl2Count":rig_count,"verifiedSkl2Mounts":rig_mounts(rig),
       "derivedFrom":[a.pin(path) for path in ORIGINALS],"frame":{"axes":["maternal left","superior","anterior"],
           "unit":"metre","maternalChartScale":chart.MOTHER_SCALE,"sourceFetalStageWeeks":34,"sourceUterusStageWeeks":36}}

def sparql(folder,vault,query,name):
    content=a.native(folder,["sparql","--vault",vault,"--query",query,"--format","json","--limit",32],name)
    return json.loads(content)["bindings"]

def prepare_semantics(folder,report):
    P=f"""# {a.COPYRIGHT}
# {a.LICENSE} {a.LICENSE_IRI}
@prefix a: <{a.NS}> .
@prefix rdfs: <http://www.w3.org/2000/01/rdf-schema#> .
@prefix dct: <http://purl.org/dc/terms/> .
@prefix skos: <http://www.w3.org/2004/02/skos/core#> .
"""
    cavity={k:f"{a.IRI}#{v}" for k,v in a.TARGETS.items()}
    FMA="http://purl.org/sig/ont/fma/fma"
    U="http://purl.obolibrary.org/obo/UBERON_"
    terms=[("FMA",FMA+"63941","Amniotic cavity"),("FMA",FMA+"323114","Intervillous space"),
           ("FMA",FMA+"7148","Stomach"),("UBERON",U+"0000301","amniotic cavity"),
           ("UBERON",U+"0000945","stomach"),("UBERON",U+"0001987","placenta"),
           ("UBERON",U+"0002331","umbilical cord"),("UBERON",U+"0000995","uterus")]
    lookup=[]
    for system,iri,label in terms:
        path=Path(f"C:/github/ontology/biomedical/{'FMA/fma' if system=='FMA' else 'uberon/uberon'}.q42")
        query=f'SELECT ?label WHERE {{ <{iri}> <http://www.w3.org/2000/01/rdf-schema#label> ?label }}'
        got=[r["?label"] for r in sparql(folder,path,query,f"{iri.rsplit('/',1)[-1]}-label.log")]
        assert label.casefold() in {s.removesuffix("@en").casefold() for s in got},(iri,got)
        lookup.append({"iri":iri,"labels":got,"vault":a.pin(path)})
    a.save(folder/"ontology-readback.json",{"bindings":lookup,"pass":True})
    I=a.IRI
    n3=[
        f'<{I}> a a:DevelopmentAssembly ; rdfs:label "Registered late-gestational maternal–fetal assembly" ; '
        f'a:namedCavity '+", ".join("<"+v+">" for v in cavity.values())+f' ; dct:license <{a.LICENSE_IRI}> ; '
        f'dct:source <https://pmc.ncbi.nlm.nih.gov/articles/PMC9714285/>, <https://pmc.ncbi.nlm.nih.gov/articles/PMC6710665/> .',
        f'<{cavity["amnion"]}> a a:BiologicalFluidDomain ; rdfs:label "Amniotic fluid in the amniotic sac" ; '
        f'a:boundedBy <{I}#amniotic-membrane> ; skos:closeMatch <{FMA}63941>, <{U}0000301> .',
        f'<{cavity["bed"]}> a a:BiologicalFluidDomain ; rdfs:label "Maternal intervillous blood in the posterior discoid placental bed" ; '
        f'a:boundedBy <{I}#posterior-fundal-discoid-placental-bed> ; skos:closeMatch <{FMA}323114> .',
        f'<{cavity["gastric"]}> a a:BiologicalFluidDomain ; rdfs:label "Swallowed fluid in the fetal gastric lumen" ; '
        f'a:boundedBy <{I}#fetal-gastric-wall> ; a:fluidWithin <{FMA}7148>, <{U}0000945> .',
        f'<{I}#umbilical-cord> a a:FetalTissue ; skos:closeMatch <{U}0002331> ; a:registeredAt '
        f'<{I}#maternal-placental-insertion>, <{I}#fetal-abdominal-insertion> .',
        f'<{I}#posterior-fundal-discoid-placental-bed> a a:PlacentalTissue ; skos:closeMatch <{U}0001987> ; '
        f'a:registeredAt <{I}#gravid-myometrium> .',
        f'<{I}#gravid-myometrium> a a:MaternalTissue ; a:partOf <{U}0000995> .',
    ]
    for role,entry in report["selectedSections"].items():
        n3.append(f'<{I}#{role}> a a:NativeSection ; rdfs:label {json.dumps(entry["label"])} ; '
                  f'a:intendedLumen <{entry["typedLumen"]}> ; a:descriptorKey "outputs/sections/{role}.json" ; '
                  f'a:requestedRosterLabel "{entry["roster"]}" .')
    for role,data in report["exactControls"].items():
        n3.append(f'<{I}#{role}> a a:ExactDiagnostic ; a:acceptedForRoster false ; '
                  f'a:descriptorKey "outputs/diagnostics/{role}.json" ; a:diagnosticRegion <{I}#unassigned-mixed-compartment-control> .')
    source=clean_write(folder,"element.n3",P+"\n".join(n3)+"\n")
    clean_write(folder,"element.shacl.ttl",P+f"""@prefix sh: <http://www.w3.org/ns/shacl#> .
a:AssemblyShape a sh:NodeShape ; sh:targetNode <{I}> ;
    sh:property [ sh:path a:namedCavity ; sh:minCount 3 ; sh:maxCount 3 ; sh:nodeKind sh:IRI ] .
a:FluidShape a sh:NodeShape ; sh:targetClass a:BiologicalFluidDomain ;
    sh:property [ sh:path a:boundedBy ; sh:minCount 1 ; sh:maxCount 1 ; sh:nodeKind sh:IRI ] .
a:SectionShape a sh:NodeShape ; sh:targetClass a:NativeSection ;
    sh:property [ sh:path a:intendedLumen ; sh:minCount 1 ; sh:maxCount 1 ; sh:nodeKind sh:IRI ] .
""")
    clean_write(folder,"element.shex",f"# {a.COPYRIGHT}\n# {a.LICENSE} {a.LICENSE_IRI}\nPREFIX a: <{a.NS}>\nSTART = @<Assembly>\n<Assembly> {{ a:namedCavity @<Fluid>{{3}} }}\n<Fluid> {{ a:boundedBy IRI }}\n")
    clean_write(folder,"rights/authorship.n3",P+f'<{I}> dct:creator "Timothy Charles Holborn" ; dct:rights "{a.COPYRIGHT}" ; dct:license <{a.LICENSE_IRI}> .\n')
    clean_write(folder,"element.rules.n3",P+f"{{ ?fluid a:boundedBy ?wall . ?wall a:registeredAt ?seat . }} => {{ ?fluid a:registeredNear ?seat . }} .\n")
    strata="\n".join(f"  {k}: {v}" for k,v in (
      ("L0","Native registered fluid and tissue field"),("L1","Parented fixed SKL2 registration"),
      ("L2","Biological fluid compartments"),("L3","Molecular kinetics outside scope"),
      ("L4","Placental implantation and late fetal taught morphology"),
      ("L5","Late-gestation human teaching context"),("L6","L6QuantumPhysics")))
    sections="\n".join(f"  {k}: outputs/sections/{k}.json" for k in TEST_ROWS)
    clean_write(folder,"manifest.q42.yaml",f"""# {a.COPYRIGHT}
# {a.LICENSE} {a.LICENSE_IRI}
schema: yaml-ld-q42/v2
id: {I}
job: {a.JOB}
status: reviewed-draft-candidate
units: metre
hmc:
  geometry: outputs/{a.SLUG}.10d
  field: outputs/{a.SLUG}.sdfb
  semantics: outputs/{a.SLUG}.q42
  element: outputs/element.q42
  defaultAnatomicalView: outputs/visibility/anatomical-window.json
strata:
{strata}
sections:
{sections}
""")
    vaults={}
    for key in ("element",a.SLUG):
        file=folder/f"{key}.q42"
        if not file.exists(): a.native(folder,["compile","--source",source,"--out",file,"--format","n3"],f"{key}-compile.log")
        picked=sparql(folder,file,f'SELECT ?cut ?lumen WHERE {{ ?cut <{a.NS}intendedLumen> ?lumen }}',f"{key}-section-query.log")
        diagnostic=sparql(folder,file,f'SELECT ?cut ?eligible WHERE {{ ?cut <{a.NS}acceptedForRoster> ?eligible }}',f"{key}-diagnostic-query.log")
        assert len(picked)==3 and {p["?lumen"] for p in picked}==set(cavity.values())
        assert len(diagnostic)==3 and all(p["?eligible"]=="false" for p in diagnostic)
        vaults[key]={"namedSelections":picked,"nonRosterControls":diagnostic,"vault":a.pin(file)}
    a.save(folder/"semantic-parity.json",{"verifiedVaults":vaults,"pass":True})

def validate(folder,leaf):
    values={
      "height_or_length_m":(.40,"Derived"),"body_mass_kg":("Synthetic regional model, mass outside scope","ModelAssumption"),
      "cortical_bmd_g_cm3":("Soft-tissue developmental teaching context","ModelAssumption"),
      "kinematic_solver_regime":("Rigid coordinate registration and paired insertion mounts","ModelAssumption"),
      "joint_swing_twist_limits":([0,0,0,0],"ModelAssumption"),
      "musculotendon_actuation_pathways":("Actuation outside the public synthetic teaching model","ModelAssumption"),
      "multiscale_strata_l0_l6":(["L0","L1","L2","L3","L4","L5","L6QuantumPhysics"],"Derived")}
    fields=[{"name":k,"value":v,"claim_basis":b} for k,(v,b) in values.items()]
    a.save(folder/"model-parameter-ledger.json",{"fields":fields})
    requests=[
        {"jsonrpc":"2.0","id":1,"method":"initialize","params":{"protocolVersion":"2025-03-26",
         "capabilities":{},"clientInfo":{"name":"assembly-author","version":"1"}}},
        {"jsonrpc":"2.0","method":"notifications/initialized"},
        {"jsonrpc":"2.0","id":2,"method":"tools/call","params":{"name":"synth_validate_model","arguments":{
          "subject_class":"HumanAnatomy","asset_10d_path":str(leaf),"fields":fields,
          "data_ttl":(folder/"element.n3").read_text(encoding="utf8"),
          "shapes_ttl":(folder/"element.shacl.ttl").read_text(encoding="utf8")}}}
    ]
    run=subprocess.run([str(a.SYNTH),"mcp"],cwd=folder,capture_output=True,encoding="utf8",
                 input="\n".join(map(json.dumps,requests))+"\n",timeout=180)
    out=[json.loads(line) for line in run.stdout.splitlines() if line.startswith("{")]
    res=next(it["result"] for it in out if it.get("id")==2)
    doc=res.get("structuredContent") or json.loads(res["content"][0]["text"])
    a.save(folder/"native-model-validation.json",doc)
    assert doc["status"]=="pass",doc

def finalize(run_name, amnion, typed_run_name=None):
    run=a.HERE/run_name
    folder=a.HERE/"canonical"
    folder.mkdir(exist_ok=True)
    files=locate(run, amnion, a.HERE/typed_run_name if typed_run_name else None)
    sections=cuts(run,files)
    report=geometry_review(run,files,sections,a.HERE/("probe-"+run.name.rsplit("-",1)[-1])/"export")
    a.save(folder/"native-geometry-and-fluids.json",report)
    prepare_semantics(folder,report)
    retained={}
    for k,f in files.items():
        prefix=a.SLUG if k=="whole" else f"registered/{k}-section-source"
        for ext in ("10d","sdfb"):
            retained[f"{prefix}.{ext}"]=(ext,f.with_suffix("."+ext))
    for group in ("sections","diagnostics"):
        for f in sorted((sections/group).glob("*.json")):
            retained[f"{group}/{f.name}"]=("json",f)
    for file,type in (("element.n3","n3"),("element.q42","q42"),(a.SLUG+".q42","q42"),
                      ("element.shacl.ttl","ttl"),("element.shex","text"),("rights/authorship.n3","n3"),
                      ("element.rules.n3","n3"),("manifest.q42.yaml","yaml")):
        retained[file]=(type,folder/file)
    for file in ("native-geometry-and-fluids.json","ontology-readback.json","semantic-parity.json"):
        retained["evidence/"+file]=("json",folder/file)
    for k,p in files.items():
        retained[f"authoring/{k}.vibe"]=("vibe",p.parent.parent/"source.vibe")
    retained["authoring/section-source.vibe"]=("vibe",sections.parent/"source.vibe")
    for file in ("assembly_chart.py","author.py","release.py","chart_clearance.py"):
        retained["authoring/"+file]=("text",a.HERE/file)
    for f in (run/"dissections/export").iterdir():
        if f.suffix in (".10d",".png"):
            retained["dissection/"+f.name]=(f.suffix[1:],f)
    view_root=run/"anatomical-window-open"
    view_native=view_root/"export/registered-maternal-fetal-dissection.10d"
    view_previews=run/"anatomical-window-open-preview"
    view_names={"front":"front-view-assumed.png","side":"side-view-assumed.png",
                 "threeQuarter":"three-quarter-view-assumed.png"}
    receipt=view_previews/"review-receipt.json"
    receipt_doc=json.loads(receipt.read_text(encoding="utf8"))
    assert any(value==a.pin(view_native)["sha256"] for value in receipt_doc["source"].values())
    view_metadata=folder/"anatomical-window.json"
    a.save(view_metadata,{"id":a.IRI+"#anatomical-window-view","displayAsset":"outputs/visibility/anatomical-window.10d",
         "intactAsset":f"outputs/{a.SLUG}.10d","defaultDisplay":"anatomical window",
         "scope":"The left abdominal wall crop is retracted and the uterus opened at X = −28 mm. Registered fetal, placental and cord components remain visible. Flexed limbs appear in the visualization as posed native teaching layers. The intact native field retains the entire sealed tissue representation.",
         "intactSource":a.pin(files["whole"]),"preparedView":a.pin(view_native),"viewReceipt":a.pin(receipt),
         "views":{k:f"outputs/visibility/{name}" for k,name in view_names.items()}})
    for key,kind,path in (("anatomical-window.json","json",view_metadata),
                          ("anatomical-window.10d","10d",view_native),
                          ("review-receipt.json","json",receipt),
                          ("anatomical-window.vibe","vibe",view_root/"source.vibe")):
        retained["visibility/"+key]=(kind,path)
    for name in view_names.values(): retained["visibility/"+name]=( "png",view_previews/name)
    outputs=[f'{{key:"{key}",kind:"{kind}",input:"{key}"}}' for key,(kind,_) in retained.items()]
    export=a.produce(folder,a.source([],outputs),a.SLUG+".hmc",
                     [(key,kind,file) for key,(kind,file) in retained.items()])
    bundle=folder/f"{a.SLUG}.hmc"
    leaf=export/f"{a.SLUG}.10d"
    strict=folder/"strict"/bundle.name
    if not strict.exists():
        a.native(folder/"strict",["produce","--reopen",bundle,"--out",strict,"--export-dir",strict.parent/"export"],"strict.log")
    assert a.pin(bundle)["sha256"]==a.pin(strict)["sha256"]
    groups=GOLD.verify_hmc_members(bundle,export,list(retained))
    assert groups==GOLD.verify_hmc_members(strict,strict.parent/"export",list(retained))
    if not (folder/"preview").exists():
        a.native(folder,["preview","--asset",leaf,"--out",folder/"preview","--hmc",bundle,"--asset-key",f"outputs/{a.SLUG}.10d"],"preview.log")
    doc=json.loads(a.native(folder,["verify-outputs",export],"verify.log"))
    assert doc["overall_technical_status"]=="pass"
    a.save(folder/"native-output-verification.json",{"verification":doc,"members":groups})
    validate(folder,leaf)
    row={"job":a.JOB,"assetId":a.IRI,"producer":a.PRODUCER,"scope":SCOPE,"openScope":OPEN_SCOPE,
         "mode":"repaired","packageRoot":a.HERE.as_posix(),
         "files":{"leaf":a.pin(leaf),"field":a.pin(leaf.with_suffix(".sdfb")),"bundle":a.pin(bundle),
             "elementVault":a.pin(folder/"element.q42"),"structureVault":a.pin(folder/f"{a.SLUG}.q42")},
         "threeViews":{k:a.pin(folder/"preview"/f"{v}-view-assumed.png") for k,v in
                       (("front","front"),("side","side"),("threeQuarter","three-quarter"))},
         "anatomicalWindowViews":{k:a.pin(export/"visibility"/name) for k,name in view_names.items()},
         "strictHmc":a.pin(strict),
         "reviewEvidence":[a.pin(folder/file) for file in ("native-geometry-and-fluids.json","native-model-validation.json",
                          "native-output-verification.json","semantic-parity.json","ontology-readback.json")]}
    selection=a.HERE/"selection.json"
    a.save(selection,row)
    flat=[*row["files"].values(),*row["threeViews"].values(),row["strictHmc"],*row["reviewEvidence"],a.pin(selection)]
    flat.extend(a.pin(export/key) for key in retained if key.startswith(("sections/","diagnostics/","registered/","dissection/","visibility/")))
    a.save(a.HERE/"producer-handoff.json",{"job":a.JOB,"assetId":a.IRI,"producer":a.PRODUCER,"scope":SCOPE,
       "openScope":OPEN_SCOPE,"reopenMatch":True,"memberKey":f"outputs/{a.SLUG}.10d",
       "sections":report["selectedSections"],"artifacts":flat})

if __name__=="__main__":
    if len(sys.argv) not in (3,4):
        raise SystemExit("Specify the proof folder and exact typed amnion candidate.")
    finalize(*sys.argv[1:])
