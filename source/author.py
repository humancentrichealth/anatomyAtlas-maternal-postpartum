"""Postpartum uterine and pelvic-floor teaching anatomy.
Copyright (c) 2026 Timothy Charles Holborn
CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""
from pathlib import Path
from math import pi,sin,cos,exp,sqrt,isfinite
import json
import os
import re
import sys
import native_helpers as h
ROOT=Path(__file__).resolve().parent
PRODUCTION=ROOT.parent.parent
os.environ["SYNTH_OUTPUT_ROOT"]=str(ROOT)
h.HERE=ROOT
CANONICAL=ROOT/"canonical"
SLUG="maternal-puerperal-uterine-involution-myometrial-contraction-lochia-cavity-and-pelvic-floor-recovery-skl2"
IRI="urn:qualia:anatomy:medical-atlas:development:maternal:"+SLUG+":r2"
h.SLUG,h.ASSET_IRI=SLUG,IRI
JOB="MATERNAL-POSTPARTUM"
PRODUCER="w70-p2-maternal-postpartum-uterus"
CAVITIES=[IRI+"#puerperal-involuting-endometrial-lumen",IRI+"#postpartum-cervical-vaginal-recovery-canal"]
WALLS=[IRI+"#uterine-myometrium-and-placental-bed",IRI+"#cervicovaginal-recovery-wall"]
ROOT_FRAME=IRI+"#external-os-model-datum"
V_SOURCE=PRODUCTION/"anatomy-wave38/adult-pelvis/adult-vaginal-compartment/r1/source/compartment.vibe"
W62_SOURCE=PRODUCTION/"anatomy-wave62/dev-birth-postpartum-skl2-r1/author.py"
F_SOURCE=PRODUCTION/"anatomy-wave60/musc-pelvic-floor-r2/canonical/source.vibe"
F_LEAF=F_SOURCE.parent/"export/female-levator-ani-coccygeus-urogenital-anal-hiatus-skl2.10d"
F_HMC=F_SOURCE.parent/"female-levator-ani-coccygeus-urogenital-anal-hiatus-skl2.hmc"
V_LEAF=Path("C:/github/anatomy/working/medical-atlas/production-wave-38-native/evidence/adult-pelvis/adult-vaginal-compartment/r1/runs/native-a/adult-vaginal-compartment.10d")
REFERENCE="https://www.jcdr.net/ReadXMLFile.aspx?id=13899"
VOLUME="https://pubmed.ncbi.nlm.nih.gov/22497320/"
RECOVERY="https://pubmed.ncbi.nlm.nih.gov/29205594/"
SCOPE="Day-one immediate and six-week postpartum teaching states registered to the same external-os datum. Includes dimensional uterine involution, contrast between a finite endometrial cavity crop and the independently patent recovery canal, posterior placental-site relief and schematic interlaced myometrial paths, and source-derived pelvic-floor recovery controls."
OPEN="Synthetic cohort-calibrated scale. The uterine cavity crop and separately open canal preserve compartment identity around an unmodelled cervical transition. Stage-to-stage deformation is an authored comparator. Perfusion, lochia flow, physiological hemostasis, patient-specific floor recovery and clinical validation remain open."
DATUM=.080
# Target dimensions from Okwor et al. tables 2 and 4, metres. In each tuple
# the order is native longitudinal Y, transverse X, and AP Z diameter.
TARGET={1:((.1451,.1097,.0854),(.0714,.0154,.0077)),42:((.0827,.0622,.0478),(.034,.0131,.0052))}
PLANES={
    "midsagittal-puerperal-involution":([1,0,0,0],0),
    "coronal-myometrial-hemostatic-bed":([0,0,1,0],0),
    "axial-postpartum-lower-segment":([0,1,0,-.055],1),
}
ROLE_NAMES=("contractile-myometrial-paths","posterior-placental-bed","left-levator-recovery","right-levator-recovery","day-one-immediate","day-forty-two")
# Normalized Wave 62 body stations. This dedicated model changes the axis
# dimensions independently, narrows the cavity to cohort dimensions and
# adds a posterior placental-bed relief to the cavity wall.
KEYS=((0,.18,.23),(.10,.26,.30),(.22,.30,.35),(.34,.48,.52),(.49,.81,.81),
      (.64,1,1),(.76,.97,.95),(.86,.83,.81),(.93,.60,.59),(.98,.26,.31),(1,.07,.06))

def profile_file(path,key):
    source=path.read_text(encoding="utf8")
    match=re.search(r"let "+key+r"\s*=.*?sections:\s*(?=\[)",source,re.S)
    return json.JSONDecoder().raw_decode(source[match.end():])[0]

def oriented(rings,inside=False):
    first=rings[0]
    signed=sum(a[0]*b[2]-a[2]*b[0] for a,b in zip(first,first[1:]+first[:1]))
    return [r if ((signed>0)!=inside) else r[::-1] for r in rings]

def uterine_rings(day,inner=False,relief=True):
    L,X,Z=TARGET[day][int(inner)]
    rows=[]
    for t,x,z in KEYS:
        if day==42 and inner and t==1:
            x,z=.15,.17
        y=DATUM+(TARGET[day][0][0]*.26 if inner else 0)+L*t
        lean=.0019*sin(pi*t) if inner else .0038*sin(2*pi*t)
        ring=[]
        count=80 if day==42 and inner else 112
        for i in range(count):
            a=2*pi*i/count
            bed=(.0010 if day==1 else .00035)*exp(-((t-.70)/.16)**2)*max(0,-sin(a))**12 if inner and relief else 0
            lobe=(.06*abs(cos(a))**12*exp(-((t-.84)/.12)**2)) if not inner else 0
            ring.append([(X/2)*x*cos(a)*(1+lobe),y,lean+(Z/2)*z*sin(a)+bed])
        rows.append(ring)
    return oriented(rows,inner)

def lower_rings(day):
    original=profile_file(V_SOURCE,"profile_mm")
    # Wave 38 profiles use mm with superior Y. Keep the full source chart,
    # align its superior z centre to the os, and apply disclosed recovery scales.
    y_top=max(p[1] for ring in original for p in ring)
    top=[p[2] for ring in original for p in ring if p[1]==y_top]
    cz=sum(top)/len(top)
    sx,sy,sz={1:(1.12,1.0,1.10),42:(.91,.94,.87)}[day]
    return [[[x*.001*sx,.077+(y-y_top)*.001*sy,(z-cz)*.001*sz] for x,y,z in ring] for ring in original]

def recover_floor(day):
    # Preserve the native Wave60 unscaled X at the lateral anchoring zone.
    # Local squeeze and elevation are confined medially and taper to zero.
    shrink=0 if day==1 else .17
    lift=0 if day==1 else .004
    src={k:profile_file(F_SOURCE,k) for k in ("pelvic_diaphragm","urogenital_inner","anorectal_inner")}
    out={}
    for key,rows in src.items():
        out[key]=[[(x*(1-shrink*exp(-(x/.04)**2)),y+lift*exp(-(x/.045)**2),z) for x,y,z in ring] for ring in rows]
    return out

def rig(source):
    refs=[ROOT_FRAME,*CAVITIES,*[IRI+"#"+k for k in ROLE_NAMES]]
    values=[]
    for i,role in enumerate(refs):
        parent="parent:0," if i else ""
        limit=.12 if i in (3,5,6) else 0
        values.append(f'{{iri:"{role}",{parent}swing_twist_rad:[{limit},{limit},{-limit},{limit}],solver_regime:0,cortical_bmd_mg_cm3:0,trabecular_bv_tv:0,bone_length_m:0.02,segment_mass_kg:0,epistemic_tier:6,observation_method:0,confidence_q8:128,flags:0,provenance_assertion_idx:0}}')
    return 'let rigged=capability.invoke("hypermedia.kinetics.compile_skl2_rig",{source:'+source+',joints:['+",".join(values)+']});'

def source_for(kind):
    day=42 if kind in ("day42","floor42","uterus42") else 1
    if kind=="uterus42":
        kind="uterus"
    refined=kind=="canal-refined"
    if refined:
        kind="canal"
    rows=[h.HEADER.replace("# ","// "),'requires [capability("capability.invoke")];']
    if kind.startswith("floor"):
        for name,rings in recover_floor(day).items():
            # Match Wave 60's original cubic profile surface and through-cut order.
            rows.append(h.loft(name,rings,samples=2))
        rows.extend(['let step=capability.invoke("hypermedia.manifold.boolean_3d",{a:pelvic_diaphragm,b:urogenital_inner,op:"difference"});',
                     'let muscle=capability.invoke("hypermedia.manifold.boolean_3d",{a:step,b:anorectal_inner,op:"difference"});'])
        rows.append(h.compile_mesh("leaf","muscle",f"pelvic-floor-day-{day}"))
        return h.file_bank(rows,{f"pelvic-floor-day-{day}.10d":"leaf"})
    if kind!="canal":
        rows.extend([h.loft("uterus",uterine_rings(day),samples=3),
                     h.loft("endometrial_cavity",uterine_rings(day,True),samples=3)])
    if kind!="uterus":
        rows.extend([h.loft("lower_profiles",lower_rings(day),caps=False,samples=1).replace("cubic","linear"),
                     'let lower=capability.invoke("hypermedia.manifold.realize_instances",{instances:{prototype:lower_profiles,points:[[0,0,0]]}});'])
    parts={"primary":["uterus","endometrial_cavity","lower"],"day42":["uterus","endometrial_cavity","lower"],
           "uterus":["uterus","endometrial_cavity"],"canal":["lower"]}[kind]
    rows.append(h.assembly("registered_state",parts))
    rows.append('let wall_mesh=capability.invoke("hypermedia.manifold.realize_instances",{instances:{prototype:registered_state.mesh,points:[[0,0,0]]}});')
    idx=int(kind=="canal")
    cavity=CAVITIES[idx]
    label={"primary":SLUG,"day42":"six-week-postpartum-reference-state","uterus":"endometrial-section-source","canal":"cervicovaginal-section-source"}[kind]
    refinement=",refinement_bounds:[[-0.019,0.050,0.008],[0.019,0.061,0.027]]" if refined else ""
    rows.append(f'let sealed=capability.invoke("hypermedia.manifold.seal_sdf_brick_10d",{{mesh:wall_mesh,entity_iri:"{IRI}",wall_iri:"{WALLS[idx]}",lumen_iri:"{cavity}",resolution:{48 if idx else 56},padding:0.003,narrow_band_voxels:4.0{refinement}}});')
    entries={label+".10d":"sealed.asset",label+".sdfb":"sealed.field"}
    if kind in ("primary","day42"):
        rows.append(rig("sealed.asset"))
        entries[label+".10d"]="rigged.container_10d"
    if kind in ("uterus","canal"):
        for n,(key,(plane,index)) in enumerate(PLANES.items()):
            if index==idx:
                rows.append(f'let cut_{n}=capability.invoke("hypermedia.manifold.configure_interactive_cutaway",{{source:sealed.asset,plane_abcd:{json.dumps(plane)}}});')
                entries["sections/"+key+".json"]=f"cut_{n}.descriptor"
    return h.file_bank(rows,entries)

def build(kind):
    folder=ROOT/("native-b" if kind in ("day42","uterus42") else "native-a")/kind
    return h.run_source(folder,source_for(kind))

if __name__=="__main__" and sys.argv[1:2]==["build"]:
    build(sys.argv[2])


def contractile_path(day):
    scale_y=TARGET[day][0][0]/TARGET[1][0][0]
    scale_x=TARGET[day][0][1]/TARGET[1][0][1]
    scale_z=TARGET[day][0][2]/TARGET[1][0][2]
    station=lambda t:(.023*scale_x*sin(t),DATUM+scale_y*(.086+.018*sin(2*t)),scale_z*(-.018+.0027*cos(t)))
    n=96
    points=[station(2*pi*i/n) for i in range(n)]
    radius=.00125 if day==1 else .00092
    out=[]
    for i,p in enumerate(points):
        tangent=h.subtract(points[(i+1)%n],points[i-1])
        norm=lambda v: tuple(x/sqrt(h.dot(v,v)) for x in v)
        u=norm(h.cross(tangent,(0,0,1)))
        v=norm(h.cross(tangent,u))
        out.append([[m+radius*(a*cos(2*pi*j/16)+b*sin(2*pi*j/16)) for m,a,b in zip(p,u,v)] for j in range(16)])
    return out+[out[0]],points

def fibers():
    rows=[h.HEADER.replace("# ","// "),'requires [capability("capability.invoke")];']
    entries={}
    for day in (1,42):
        rings,_=contractile_path(day)
        k=f"path_{day}"
        rows.append(h.loft(k,rings,caps=False,samples=1).replace("cubic","linear"))
        rows.append(f'let clean_{k}=capability.invoke("hypermedia.manifold.realize_instances",{{instances:{{prototype:{k},points:[[0,0,0]]}}}});')
        rows.append(h.compile_mesh(f"leaf_{day}","clean_"+k,f"myometrial-figure-eight-day-{day}"))
        entries[f"myometrial-figure-eight-day-{day}.10d"]=f"leaf_{day}"
    return h.run_source(ROOT/"native-a/fibers",h.file_bank(rows,entries))

if __name__=="__main__" and sys.argv[1:]==["fibers"]:
    fibers()

C_SOURCE=Path("C:/github/anatomy/working/medical-atlas/production-wave-03/uterus-cervix/native-candidate-r1/uterine-cervix-continuous-loft/source.vibe")
C_LEAF=C_SOURCE.parent/"members/uterine-cervix.10d"

def cervical_context():
    profile=profile_file(C_SOURCE,"tissue")
    rings=[[[x*.01,DATUM+(y+3.075)*.01,z*.01] for x,y,z in row] for row in profile]
    rows=[h.HEADER.replace("# ","// "),'requires [capability("capability.invoke")];',
          h.loft("cervix",rings,caps=False,samples=1).replace("cubic","linear"),
          h.compile_mesh("cervical_comparator","cervix","registered-adult-cervical-os-comparator")]
    return h.run_source(ROOT/"native-a/cervix",h.file_bank(rows,{"registered-adult-cervical-os-comparator.10d":"cervical_comparator"}))

if __name__=="__main__" and sys.argv[1:]==["cervix"]:
    cervical_context()

def xyz_mesh(path):
    _,p,f,b=h.mesh_data(path)
    return p,f,b,[tuple(p[j] for j in triangle) for triangle in f]

def axis_centroids(path,axis,levels):
    _,_,_,tri=xyz_mesh(path)
    result=[]
    for level in levels:
        plane=[int(i==axis) for i in range(3)]+[-level]
        info=h.cut_contours(tri,plane)
        assert not info["openVertices"] and info["cavities"],(path,plane,info)
        result.append((level,info))
    return result

def sample_field(path,points):
    origin,step,scale,n,dist=h.field_read(path)
    values=[]
    for p in points:
        loc=tuple(round((x-a)/s) for x,a,s in zip(p,origin,step))
        q=tuple(a+s*i for a,s,i in zip(origin,step,loc))
        values.append({"pointM":p,"sampleM":q,"grid":loc,"signedDistanceM":dist.get(loc,32767*scale)})
    return values

def signed_component(path,point):
    origin,step,scale,n,dist=h.field_read(path)
    start=tuple(round((x-a)/s) for x,a,s in zip(point,origin,step))
    assert dist.get(start,-1)>0,(path,point,start,dist.get(start))
    directions=[tuple(k*v for v in t) for k in (1,-1) for t in ((1,0,0),(0,1,0),(0,0,1),(1,1,0),(1,0,1),(0,1,1),(1,1,1))]
    reached={start}
    queue=[start]
    boundary=False
    for a in queue:
        if any(i in (0,m-1) for i,m in zip(a,n)):
            boundary=True
            break
        for d in directions:
            b=tuple(i+j for i,j in zip(a,d))
            if b not in reached and dist.get(b,32767*scale)>0 and all(0<=i<m for i,m in zip(b,n)):
                reached.add(b)
                queue.append(b)
    return {"anchorM":point,"positiveGridNodesVisited":len(reached),"reachesExterior":boundary,
            "gridSpacingM":step,"field":h.pin(path)}

def state_metrics(path,day):
    p,f,b,tri=xyz_mesh(path)
    bounds=h.topology(path)
    assert bounds["passClosed"] and bounds["triangles"]>=4500 and not h.proper_intersections(path)["properCrossings"],path
    rings=uterine_rings(day)
    wanted=TARGET[day][0]
    body=[v for v in p if v[1]>DATUM-.000002]
    x_span=max(v[0] for v in body)-min(v[0] for v in body)
    y_span=max(v[1] for v in body)-min(v[1] for v in body)
    dy=TARGET[day][0][0]
    ys=[DATUM+dy*t for t,_,_ in KEYS[3:-2]]
    ap=[]
    for y in ys:
        section=h.cut_contours(tri,[0,1,0,-y])
        contour=max(section["loops"],key=lambda a:a["areaMm2"])
        z=[point[1] for point in contour["planePointsM"]]
        ap.append(max(z)-min(z))
    plan=[y_span,x_span,max(ap)]
    assert max(abs(x-y) for x,y in zip(plan,wanted))<.0035,(path,plan,wanted)
    lower,last=.26*dy,DATUM+dy
    starts=DATUM+lower
    cavity_y=[starts+TARGET[day][1][0]*k for k in (.26,.49,.64,.76,.90)]
    pockets=axis_centroids(path,1,cavity_y)
    center=pockets[2][1]["cavities"][0]["centroidM"]
    outer=max(bounds["components"],key=lambda c:c["signedVolumeMm3"])
    negative=[c for c in bounds["components"] if c["signedVolumeMm3"]<0]
    assert len(negative)==1,(path,bounds)
    local_bounds=negative[0]["boundsM"]
    cavity_bounds=[local_bounds[1][j]-local_bounds[0][j] for j in (1,0,2)]
    return dict(day=day,nativeCavityBoundsM=cavity_bounds,nativeOuterBoundsM=outer["boundsM"],dimensionsOrder=["longitudinal","transverse","anteroposterior"],nativeBodyM=plan,
                cohortBodyTargetsM=wanted,cohortCavityTargetsM=TARGET[day][1],stageSource=h.pin(path),
                bodyTotalVolumeMl=outer["signedVolumeMm3"]*.001,cavityVolumeMl=-negative[0]["signedVolumeMm3"]*.001,
                endometrialSliceAreasMm2=[a["cavities"][0]["areaMm2"] for _,a in pockets],
                endometrialSliceYModelM=cavity_y,endometrialCenterM=center,topology=bounds)

def contraction_control(day,load):
    if not isinstance(load,(float,int)) or isinstance(load,bool) or not isfinite(load) or not 0<=load<=1:
        raise ValueError("The normalized modeled contraction must be finite in [0,1]")
    rings,center=contractile_path(day)
    center_y=(center[0][1]+center[len(center)//2][1])/2
    moved=[(x*(1-.12*load),center_y+(y-center_y)*(1-.08*load),z) for x,y,z in center]
    def length(points):
        return sum(sqrt(h.dot(d,d)) for a,b in zip(points,points[1:]+points[:1]) for d in [h.subtract(a,b)])
    return {"teachingDay":day,"normalizedActuation":load,"fixedExternalOsModelM":[0,DATUM,0],
            "projectedTransverseGain":1-.12*load,"longitudinalGain":1-.08*load,
            "centerlineLengthM":length(moved),"unactuatedCenterlineLengthM":length(center),
            "minimumTransverseLobeSpanM":max(x[0] for x in moved)-min(x[0] for x in moved),
            "pathStationCoordinatesM":moved}
    
def bed_and_fibers(day,field,stage):
    with_relief=uterine_rings(day,True,True)
    control=uterine_rings(day,True,False)
    changes=[(p[2]-q[2],p) for a,b in zip(with_relief,control) for p,q in zip(a,b)]
    displacement,point=max(changes)
    tissue_below=[point[0],point[1],point[2]-(.006 if day==1 else .0045)]
    lochia_above=[point[0],point[1],point[2]+(.003 if day==1 else .0026)]
    signed=sample_field(field,[tissue_below,lochia_above])
    rings,center=contractile_path(day)
    function=[]
    for a,b in zip(center,center[1:]+center[:1]):
        function.append(sqrt(h.dot(h.subtract(a,b),h.subtract(a,b))))
    physical=ROOT/"native-a/fibers/export"/f"myometrial-figure-eight-day-{day}.10d"
    audit=h.topology(physical)
    assert audit["passClosed"] and not h.proper_intersections(physical)["properCrossings"],physical
    path_samples=sample_field(field,center[::4])
    assert all(r["signedDistanceM"]<0 for r in path_samples),(day,path_samples)
    crossing_z=abs(center[0][2]-center[len(center)//2][2])
    return dict(posteriorBedReliefM=displacement,posteriorBedLandmarkModelM=point,
                physicalTissueAndAdjacentLumenProbe=signed,figureEightSource=h.pin(physical),
                physicalFigureEightTriangleCount=audit["triangles"],schematicPathLengthM=sum(function),
                crossoverAnteriorPosteriorSeparationM=crossing_z,nativePathMedialSamples=path_samples)

def floor_metrics(day):
    source=ROOT/f"native-a/floor{day}/export/pelvic-floor-day-{day}.10d"
    _,_,b,tri=xyz_mesh(source)
    audit=h.topology(source)
    assert audit["passClosed"],(source,audit)
    # Sample a homologous plane within both retained hiatus walls. Select
    # the anterior of two cavities by centroid Z where both are traversed.
    sections=[]
    for y in [i*.0025 for i in range(-12,14)]:
        info=h.cut_contours(tri,[0,1,0,-y])
        if len(info["cavities"])>=2 and not info["openVertices"]:
            section=max(info["cavities"],key=lambda c:c["centroidM"][2])
            sections.append({"planeYModelM":y,"urogenitalHiatus":section})
    return dict(day=day,model=h.pin(source),boundsM=b,crossSections=sections)

def semantics(folder):
    head=h.prefixes()
    e=f'<{IRI}>'
    concepts={
        "Uterus":[(h.VAULT_FMA,"http://purl.org/sig/ont/fma/fma17558"),(h.VAULT_UBERON,"http://purl.obolibrary.org/obo/UBERON_0000995")],
        "Vagina":[(h.VAULT_FMA,"http://purl.org/sig/ont/fma/fma19949"),(h.VAULT_UBERON,"http://purl.obolibrary.org/obo/UBERON_0000996")],
        "LevatorAni":[(h.VAULT_FMA,"http://purl.org/sig/ont/fma/fma19726")],
    }
    results=[]
    rows=[head,f"{e} a a:PostpartumReference .",
          f"{e} dct:creator \"Timothy Charles Holborn\" .",f"{e} dct:license <{h.LICENSE_IRI}> .",
          f"{e} dct:source <{REFERENCE}> .",f"{e} dct:source <{VOLUME}> .",f"{e} dct:source <{RECOVERY}> ."]
    for key,items in concepts.items():
        for vault,iri in items:
            query=f"SELECT ?label WHERE {{ <{iri}> <http://www.w3.org/2000/01/rdf-schema#label> ?label . }}"
            vals=h.sparql(vault,query)
            assert vals,(key,iri)
            results.append(dict(region=key,vault=h.pin(vault),iri=iri,query=query,labels=vals))
            rows.append(f'<{IRI}#{key}> a:ontologyCrossReference <{iri}> .')
    for idx,cavity in enumerate(CAVITIES):
        rows.extend([f'{e} a:containsNamedRegion <{cavity}> .',f'<{cavity}> a a:MeasuredAnatomicalVoid .',
                     f'<{cavity}> a:wall <{WALLS[idx]}> .'])
    for key,(_,idx) in PLANES.items():
        node=f'<{IRI}#{key}>'
        rows.extend([f'{node} a a:NativeSection .',f'{node} a:sectionKey "{key}" .',
                     f'{node} a:sectionLumen <{CAVITIES[idx]}> .'])
    for day,role in ((1,"day-one-immediate"),(42,"day-forty-two")):
        rows.extend([f'<{IRI}#{role}> a a:EducationalPuerperalState .',f'<{IRI}#{role}> a:nominalDaysPostpartum {day} .',
                     f'<{IRI}#{role}> a:osDatum <{ROOT_FRAME}> .',f'{e} a:teachingStage <{IRI}#{role}> .'])
    rows.append(f'<{IRI}#posterior-placental-bed> a a:MyometrialTissueRelief .')
    shape=head+'''
a:SectionShape a sh:NodeShape ; sh:targetClass a:NativeSection ;
    sh:property a:KeyShape, a:CavityShape .
a:KeyShape a sh:PropertyShape ; sh:path a:sectionKey ; sh:minCount 1 ; sh:maxCount 1 ; sh:datatype xsd:string .
a:CavityShape a sh:PropertyShape ; sh:path a:sectionLumen ; sh:minCount 1 ; sh:maxCount 1 ; sh:nodeKind sh:IRI .
a:StageShape a sh:NodeShape ; sh:targetClass a:EducationalPuerperalState ;
    sh:property a:DatumShape, a:DayShape .
a:DatumShape a sh:PropertyShape ; sh:path a:osDatum ; sh:minCount 1 ; sh:maxCount 1 ; sh:nodeKind sh:IRI .
a:DayShape a sh:PropertyShape ; sh:path a:nominalDaysPostpartum ; sh:minCount 1 ; sh:maxCount 1 ; sh:datatype xsd:integer .
'''
    docs={
      "element.n3":"\n".join(rows)+"\n",
      "element.shacl.ttl":shape,
      "element.shex":h.HEADER+f'PREFIX a: <{h.NS}>\nPREFIX xsd: <http://www.w3.org/2001/XMLSchema#>\nSTART = @<NativeSection>\n<NativeSection> {{ a:sectionKey xsd:string ; a:sectionLumen IRI }}\n',
      "authorship.n3":head+f'{e} dct:creator "Timothy Charles Holborn" ; dct:rights "{h.RIGHTS}" ; dct:license <{h.LICENSE_IRI}> .\n',
      "partonomy-rules.n3":head+"{ ?section a:sectionLumen ?lumen . ?lumen a:wall ?wall . } => { ?section a:sectionWall ?wall . } .\n",
      "species.md":h.HEADER+"\n## Homo sapiens postpartum reference\n\n"+SCOPE+"\n\n"+OPEN+
        f"\n\nDay 1 and day 42 organ and cavity dimensions come from the population means, in Tables 2 and 4 of the Enugu cohort of 400 participants. The separate Swedish cohort contributes observed volume trends. The floor comparator uses illustrative geometry offsets rather than population hiatal area calibrations. [Okwor et al.]({REFERENCE}) [Belachew et al.]({VOLUME}) [Puborectalis cohort]({RECOVERY})\n",
      "manifest.q42.yaml":h.HEADER+f"""schema: yaml-ld-q42/v2
asset_id: {IRI}
copyright: "{h.RIGHTS}"
license: "{h.LICENSE}"
license_iri: "{h.LICENSE_IRI}"
species: Homo sapiens
stage: postpartum-teaching
geometry_unit: m
frame: "+X left, +Y cranial, +Z anterior; external-os reference at (0,0.080,0) m"
strata:
  L0: "Native signed myometrial and recovery-canal walls"
  L1: "Static stage anchors and constrained SKL2 contraction controls"
  L2: "Authored mural relief and pelvic-floor shape comparator"
  L3: "Hemostasis chemistry unbound"
  L4: "Tissue repair kinetics unbound"
  L5: "Ecological scale unbound"
  L6: L6QuantumPhysics
"""}
    docs["rights/authorship.n3"]=docs["authorship.n3"]
    for key,val in docs.items():
        h.write_text(folder/key,val)
    graphs=[]
    query=f"SELECT ?key ?c WHERE {{ ?s <{h.NS}sectionKey> ?key . ?s <{h.NS}sectionLumen> ?c . }}"
    stage_query=f"SELECT ?s ?d WHERE {{ ?s <{h.NS}nominalDaysPostpartum> ?d . }}"
    for name in ("element",SLUG):
        vault=folder/f"{name}.q42"
        if not vault.is_file():
            h.native(folder,["compile","--source",folder/"element.n3","--out",vault,"--format","n3"],folder/f"{name}-compile.log")
        got=h.sparql(vault,query)
        stages=h.sparql(vault,stage_query)
        expected={(key,CAVITIES[idx]) for key,(_,idx) in PLANES.items()}
        assert {(s["?key"],s["?c"].strip("<>")) for s in got}==expected,got
        assert len(stages)==2,stages
        graphs.append(dict(vault=h.pin(vault),sections=got,stages=stages))
    assert graphs[0]["sections"]==graphs[1]["sections"] and graphs[0]["stages"]==graphs[1]["stages"]
    h.write_json(folder/"ontology-and-vault-readback.json",{"sourceLabels":results,"sectionQuery":query,"stageQuery":stage_query,"vaults":graphs},overwrite=True)
    return [*docs,"element.q42",SLUG+".q42","ontology-and-vault-readback.json"]

if __name__=="__main__" and sys.argv[1:]==["semantics"]:
    semantics(CANONICAL)



def section_metrics(uterus_export,canal_export):
    out={}
    for name,(plane,idx) in PLANES.items():
        base=(uterus_export,canal_export)[idx]
        descriptor=base/"sections"/(name+".json")
        source=base/(("endometrial","cervicovaginal")[idx]+"-section-source.10d")
        record=json.loads(descriptor.read_text(encoding="utf8"))
        assert record["source_sha256"]==h.sha(source) and record["plane_abcd"]==plane,record
        groups={g["surface_region"]:g for g in record["pick_groups"]}
        assert groups[1]["iri"]==WALLS[idx] and groups[2]["iri"]==CAVITIES[idx],groups
        assert record["lumen_triangles"]>=350 and record["cut_wall_triangles"]>=200,record
        _,_,_,tri=xyz_mesh(source)
        contours=h.cut_contours(tri,plane)
        assert not contours["openVertices"] and len(contours["cavities"])==1,(name,contours)
        out[name]={"descriptor":h.pin(descriptor),"source":h.pin(source),
                  "planeAbcd":plane,"orientationChangeDegrees":0,"lumenTriangles":record["lumen_triangles"],
                  "wallTriangles":record["cut_wall_triangles"],"wallIri":WALLS[idx],"lumenIri":CAVITIES[idx],
                  "nativeContour":contours["cavities"][0],"registeredPlaneInPrimaryFrame":True}
    return out

def metric_gate(roots):
    base,d42,u,ul42,c,plain,floor1,floor42,fib,cerv=(roots[k] for k in
           ("primary","day42","uterus","uterus42","canal-refined","canal","floor1","floor42","fibers","cervix"))
    native=base/(SLUG+".10d")
    reduced=d42/"six-week-postpartum-reference-state.10d"
    stages=[state_metrics(native,1),state_metrics(reduced,42)]
    local_fields=[u/"endometrial-section-source.sdfb",ul42/"endometrial-section-source.sdfb"]
    full_fields=[base/(SLUG+".sdfb"),d42/"six-week-postpartum-reference-state.sdfb"]
    for stage,path in zip(stages,(native,reduced)):
        stage["lowerRecoveryCanalY55Contour"]=axis_centroids(path,1,[.055])[0][1]["cavities"][0]
    closures=[]
    for i,m in enumerate(stages):
        center=m["endometrialCenterM"]
        region=signed_component(local_fields[i],center)
        whole=signed_component(full_fields[i],center)
        assert not region["reachesExterior"] and not whole["reachesExterior"],(i,region,whole)
        closures.append({"day":m["day"],"finiteTeachingCrop":region,"fullPrimaryOrStageField":whole})
    canal=plain/"cervicovaginal-section-source.10d"
    assert h.section_bytes(canal,1)==h.section_bytes(c/"cervicovaginal-section-source.10d",1)
    canal_planes=axis_centroids(canal,1,[.006,.010,.016,.022,.029,.037,.044,.051,.055,.063,.069,.074])
    anchors=[meta["cavities"][0]["centroidM"] for _,meta in canal_planes]
    cp=canal.with_suffix(".sdfb")
    route=sample_field(cp,anchors)
    assert all(r["signedDistanceM"]>0 for r in route),route
    through=signed_component(cp,anchors[len(anchors)//2])
    assert through["reachesExterior"],through
    beds=[bed_and_fibers(day,field,m) for day,field,m in zip((1,42),local_fields,stages)]
    for bed in beds:
        a,b=bed["physicalTissueAndAdjacentLumenProbe"]
        assert a["signedDistanceM"]<0<b["signedDistanceM"],(a,b)
    floors=[floor_metrics(day) for day in (1,42)]
    maxareas=[max(r["urogenitalHiatus"]["areaMm2"] for r in floor["crossSections"]) for floor in floors]
    assert maxareas[1]<maxareas[0]
    assert stages[1]["bodyTotalVolumeMl"]<stages[0]["bodyTotalVolumeMl"]
    assert stages[1]["cavityVolumeMl"]<stages[0]["cavityVolumeMl"]
    assert beds[1]["schematicPathLengthM"]<beds[0]["schematicPathLengthM"]
    parts0,parts42=(s["topology"]["components"] for s in stages)
    ends=[max(c["boundsM"][1][1] for c in parts if c["boundsM"][1][1]<DATUM) for parts in (parts0,parts42)]
    for y in ends:
        assert abs(DATUM-y-.003)<1e-5,(DATUM,y)
    cpath=cerv/"registered-adult-cervical-os-comparator.10d"
    ct=h.topology(cpath)
    assert ct["passClosed"]
    return {"nativeMesh":stages[0]["topology"],"stages":stages,"endometrialClosureByStage":closures,
            "cervicovaginalNativeRoute":{"source":h.pin(canal),"throughConnectivity":through,"signedAnchors":route,
                                        "positiveCrossSections":[a["cavities"][0] for _,a in canal_planes],
                                        "scope":"Open source-derived vaginal portion and separately registered adult cervical os comparator."},
            "externalOsChart":{"fixedModelM":[0,DATUM,0],"uterineAndLowerSourceCropGapM":[DATUM-y for y in ends],
                "cervicalContext":h.pin(cpath),"cervicalSource":h.pin(C_LEAF),"cervicalSourceToAtlasScale":.01,
                "cervicalSourceTranslationM":[0,DATUM+.03075,0],"cervicalSourceRotationWxyz":[1,0,0,0],
                "scope":"Separate native cervical comparator supplies external and internal os reference. Its tissue overlays the basal chart only when displayed as a comparator. Cross-organ flow and cervical transition are outside the model."},
            "hemostaticBedAndFigureEight":beds,"pelvicFloorRecovery":{"nativeStates":floors,"nativeMaxAnteriorHiatusAreasMm2":maxareas,
                                "areaRatio":maxareas[1]/maxareas[0],
                "fixedSharedPlaneYModelM":-.01,
                "fixedSharedPlaneAreasMm2":[next(r["urogenitalHiatus"]["areaMm2"]
                    for r in f["crossSections"] if r["planeYModelM"]==-.01) for f in floors],
                "sampledMaximaScope":"Each maximum is over modeled stations of a state, independent of regional lift.",
                "medialLiftM":.004,"medialWidthScale":.83,
                "scope":"Wave60-based geometric comparator in its original pelvic chart with shared transforms and a fixed transverse lateral neighborhood. No patient pressure or healing trajectory."},
            "sectionGate":section_metrics(u,c),"modelScope":OPEN}

def native_skl2(leaf):
    rig=h.section_bytes(leaf,16)
    wire=h.section_bytes(leaf,8)
    ver,_,n=h.unpack_from("<HHH",rig,4)
    assert rig[:4]==b"SKL2" and ver==2 and wire[:4]==b"CBLD" and n==9
    seen={}
    for i,iri in enumerate([ROOT_FRAME,*CAVITIES,*[IRI+"#"+k for k in ROLE_NAMES]]):
        item,parent=h.unpack_from("<QH",rig,32+64*i)
        hashed=0xcbf29ce484222325
        for byte in iri.encode("utf8"):
            hashed=((hashed^byte)*0x100000001b3)&0xffffffffffffffff
        assert (hashed&0x0fffffffffffffff)==item and iri.encode("utf8") in wire,(i,iri)
        if i:
            assert parent==0
        seen[iri]={"index":i,"parent":parent,"identityHex":f"{item:016x}",
                   "swingTwistLimitsRad":h.unpack_from("<4f",rig,32+64*i+16)}
    return {"version":ver,"jointCount":n,"joints":seen,"leaf":h.pin(leaf)}

def stage_selector(export,phase):
    if isinstance(phase,bool) or phase not in ("day-one","six-weeks"):
        raise ValueError("Select day-one or six-weeks")
    name=SLUG+".10d" if phase=="day-one" else "stages/six-week-postpartum-reference-state.10d"
    leaf=export/name
    assert leaf.is_file()
    return {"name":phase,"nativeLeaf":h.pin(leaf),"fixedExternalOsModelM":[0,DATUM,0],"nativeRig":native_skl2(leaf)}

if __name__=="__main__" and sys.argv[1:2]==["phase"]:
    print(json.dumps(stage_selector(CANONICAL/"export",sys.argv[2]),indent=2))


def supplemental():
    from concurrent.futures import ThreadPoolExecutor
    sources=[(k,p) for k in ("day42","floor1","floor42","fibers","cervix") for p in sorted((build_roots()[k]).glob("*.10d"))]
    def render(pair):
        kind,p=pair
        dest=p.parent.parent/(p.stem+"-preview")
        names=("front-view-assumed.png","side-view-assumed.png","three-quarter-view-assumed.png","review-receipt.json")
        if not dest.is_dir():
            h.native(dest.parent,["preview","--asset",p,"--out",dest],dest.with_suffix(".log"))
        return [dest/name for name in names]
    with ThreadPoolExecutor(max_workers=2) as pool:
        return [p for result in pool.map(render,sources) for p in result]

def build_roots():
    kinds=("primary","day42","uterus","uterus42","canal-refined","canal","floor1","floor42","fibers","cervix")
    return {k:ROOT/("native-b" if k in ("day42","uterus42") else "native-a")/k/"export" for k in kinds}

def compile_evidence():
    run=CANONICAL
    run.mkdir(parents=True,exist_ok=True)
    audit=metric_gate(build_roots())
    patch=bed_cut()
    d=json.loads(patch.read_text(encoding="utf8"))
    y,z=audit["hemostaticBedAndFigureEight"][0]["posteriorBedLandmarkModelM"][1:]
    audit["posteriorBedSupplementaryCoronal"]={"descriptor":h.pin(patch),
       "sourceSha256":d["source_sha256"],"wallTriangles":d["cut_wall_triangles"],
       "lumenTriangles":d["lumen_triangles"],"planeAbcd":d["plane_abcd"],
       "planeOffsetFromPrescribedM":-.001262,"landmarkYModelM":y,
       "absolutePlaneToDorsalReliefPeakM":abs(z+.001262),
       "scope":"The exact Z=0 primary coronal panel is the registration view. The slightly posterior parallel comparator intersects the modeled placental-site relief. Its wall is myometrium."}

    h.write_json(run/"topology-and-openings.json",audit,overwrite=True)
    return audit

def assemble():
    run=CANONICAL
    roots=build_roots()
    data=compile_evidence()
    semantic=semantics(run)
    bindings=[]
    src=roots["primary"].parent/"source.vibe"
    h.write_text(run/"source.vibe",src.read_text(encoding="utf8"))
    for kind,folder in roots.items():
        prefix={"primary":"","day42":"stages/","uterus":"","canal-refined":"","uterus42":"stages/day42-uterine-field/",
                "canal":"controls/unrefined-cervicovaginal/","floor1":"stages/","floor42":"stages/",
                "fibers":"studies/","cervix":"studies/"}[kind]
        for p in sorted(folder.glob("*.10d"))+sorted(folder.glob("*.sdfb"))+sorted((folder/"sections").glob("*.json")):
            key=prefix+p.relative_to(folder).as_posix()
            bindings.append((key,p))
        bindings.append((f"authoring/{kind}.vibe",folder.parent/"source.vibe"))
    patch=bed_cut()
    bindings.extend([("bed-region/"+patch.name,patch),("authoring/posterior-bed-cut.vibe",patch.parents[2]/"source.vibe")])
    src_register={"sourceStudies":{"dimensions":REFERENCE,"serialVolume":VOLUME,"levatorRecovery":RECOVERY},
       "retainedSourceAssets":{"wave62InvolutionAuthor":h.pin(W62_SOURCE),"wave38VaginalProfiles":h.pin(V_SOURCE),
          "wave38VaginalLeaf":h.pin(V_LEAF),"wave60PelvicFloorProfiles":h.pin(F_SOURCE),"wave60PelvicFloorLeaf":h.pin(F_LEAF),
          "wave60PelvicFloorBundle":h.pin(F_HMC),"wave03CervixProfiles":h.pin(C_SOURCE),"wave03CervixLeaf":h.pin(C_LEAF)},
       "sourceMappingScope":OPEN}
    h.write_json(run/"source-register.json",src_register,overwrite=True)
    bindings.extend((k,run/k) for k in semantic+["source.vibe","source-register.json","topology-and-openings.json"])
    args=[]
    vibe=[]
    assert len({key for key,_ in bindings})==len(bindings)
    for i,(key,path) in enumerate(bindings):
        tag=f"member-{i}"
        kind=path.suffix[1:]
        args+=["--input",tag,kind,path]
        vibe.append(f'{{key:"{key}",kind:"{kind}",input:"{tag}"}}')
    repr_path=run/"repack.vibe"
    h.write_text(repr_path,h.HEADER.replace("# ","// ")+"let mut asset={files:[\n"+",\n".join(vibe)+"\n]};\n")
    bundle=run/(SLUG+".hmc")
    exp=run/"export"
    if not bundle.is_file():
        h.native(run,["produce","--profile","files","--quality-profile","production16","--source",repr_path,
                    "--out",bundle,"--export-dir",exp,"--present",run/(SLUG+".html"),*args],run/"produce.log")
    members=h.verify_hmc_members(bundle,exp,[k for k,_ in bindings])
    leaf=exp/(SLUG+".10d")
    field=exp/(SLUG+".sdfb")
    rig=native_skl2(leaf)
    states=[stage_selector(exp,k) for k in ("day-one","six-weeks")]
    assert states[0]["nativeLeaf"]["sha256"]!=states[1]["nativeLeaf"]["sha256"]
    for bad in (True,"hospital","day42",""):
        try:
            stage_selector(exp,bad)
        except ValueError:
            continue
        raise AssertionError(f"Accepted invalid teaching control {bad!r}")
    actuations={}
    for day in (1,42):
        controls=[contraction_control(day,t) for t in (0,.25,.5,.75,1)]
        assert all(a["centerlineLengthM"]>b["centerlineLengthM"] for a,b in zip(controls,controls[1:]))
        actuations[day]=controls
    for bad in (True,float("nan"),-.01,1.01):
        try:
            contraction_control(1,bad)
        except ValueError:
            continue
        raise AssertionError("Accepted an invalid contraction value")
    h.write_json(run/"stage-control-witness.json",{"positiveSelectors":states,"contractionControls":actuations,
       "contractionReplay":"python -B author.py contraction 1 0.5",
       "scope":"Schematic deformation of encoded figure-eight path cross section. Lumen pressure, occlusion and clinical hemostasis remain unmeasured.",
       "invalidContractionRejected":["boolean","NaN","negative","greater than one"],
       "rejectedSelectors":[True,"hospital","day42",""],"replay":"python -B author.py phase day-one | six-weeks",
       "temporalScope":OPEN},overwrite=True)
    h.write_json(run/"hmc-member-sha256.json",dict(bundle=h.pin(bundle),members=members),overwrite=True)
    gate={"pass":True,"geometryPass":True,"numericRosterPass":True,"approvedScopePass":True,"sections":data["sectionGate"],"nativeRig":rig}
    h.write_json(run/"cavity-iri-gate.json",gate,overwrite=True)
    strict=h.reopen_overlay(run,bundle)
    preview=h.preview_overlay(run,bundle,leaf)
    h.verify_overlay(run)
    check=json.loads((run/"verify-outputs.log").read_text(encoding="utf8"))
    assert check["overall_technical_status"]=="pass"
    val=h.validate_overlay(run,leaf,data)
    native=h.identity_from_10d(leaf)
    assert native["mesh_triangle_count"]>=4500 and all(native[k] for k in ("has_holo","has_skl2","has_sdfb","has_cbld")) and not native["has_aref"]
    files={k:h.pin(p) for k,p in dict(leaf=leaf,field=field,bundle=bundle,elementVault=exp/"element.q42",structureVault=exp/(SLUG+".q42")).items()}
    views={name:h.pin(preview/(key+"-view-assumed.png")) for name,key in (("front","front"),("side","side"),("threeQuarter","three-quarter"))}
    evidence=[run/k for k in ("cavity-iri-gate.json","topology-and-openings.json","source-register.json","ontology-and-vault-readback.json",
                               "stage-control-witness.json","native-model-validation-receipt.json","hmc-member-sha256.json")]
    row={"job":JOB,"assetId":IRI,"producer":PRODUCER,"scope":SCOPE,"openScope":OPEN,"mode":"repaired","packageRoot":ROOT.as_posix(),
          "files":files,"threeViews":views,"strictHmc":h.pin(strict),"reviewEvidence":[h.pin(p) for p in evidence]}
    selection=ROOT/"selection.json"
    h.write_json(selection,{"rows":[row]},overwrite=True)
    paths=[ROOT/"author.py",ROOT/"native_helpers.py",selection,strict,bundle,repr_path,
            *[exp/k for k,_ in bindings],*[Path(v["path"]) for v in views.values()],*evidence,
            *[run/k for k in ("model-parameter-ledger.json","verify-outputs.log","validate-model.log","strict-reopen.log","preview/review-receipt.json")],
            *supplemental()]
    handoff={"schema":"qualia.anatomy.producer-handoff/v1","job":JOB,"jobIds":[JOB],"assetId":IRI,"producer":PRODUCER,"wave":70,
             "status":"engineering-candidate","packageRoot":ROOT.as_posix(),"canonicalRoot":run.as_posix(),"scope":SCOPE,"openScope":[OPEN],
             "synth":h.pin(h.SYNTH,h.SYNTH_SHA),"inspect10d":native,"cavityIriGate":gate,
             "technicalStatus":check["overall_technical_status"],"modelValidationStatus":val["status"],"reopenMatch":h.sha(bundle)==h.sha(strict),
             "artifacts":[h.pin(p) for p in dict.fromkeys(paths)]}
    path=ROOT/"producer-handoff.json"
    h.write_json(path,handoff,overwrite=True)
    print(h.pin(path),h.pin(selection),flush=True)

if __name__=="__main__" and sys.argv[1:2]==["contraction"]:
    print(json.dumps(contraction_control(int(sys.argv[2]),float(sys.argv[3])),indent=2))

if __name__=="__main__" and sys.argv[1:]==["previews"]:
    supplemental()

def bed_cut():
    folder=ROOT/"native-a/bed-cut"
    path=ROOT/"native-a/uterus/export/endometrial-section-source.10d"
    rows=[h.HEADER.replace("# ","// "),'requires [capability("capability.invoke")];']
    plane=[0,0,1,.001262]
    rows.append(f'let bed_cut=capability.invoke("hypermedia.manifold.configure_interactive_cutaway",{{source:"native-uterus",plane_abcd:{json.dumps(plane)}}});')
    vibe=h.file_bank(rows,{"bed-region/coronal-posterior-bed-offset-1p262mm.json":"bed_cut.descriptor"})
    src=folder/"source.vibe"
    h.write_text(src,vibe)
    out=folder/"export"
    bundle=folder/"source-leaf.hmc"
    if not bundle.is_file():
        h.native(folder,["produce","--profile","files","--quality-profile","production16","--source",src,
                         "--out",bundle,"--export-dir",out,"--input","native-uterus","10d",path],folder/"produce.log")
    p=out/"bed-region/coronal-posterior-bed-offset-1p262mm.json"
    d=json.loads(p.read_text(encoding="utf8"))
    assert d["source_sha256"]==h.sha(path)
    return p

if __name__=="__main__" and sys.argv[1:]==["bed-cut"]:
    print(bed_cut())


if __name__=="__main__" and sys.argv[1:]==["assemble"]:
    assemble()

if __name__=="__main__" and sys.argv[1:]==["metric-gate"]:
    compile_evidence()
