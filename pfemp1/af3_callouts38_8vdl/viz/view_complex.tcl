# view_complex.tcl -- Interactive VMD viewer for an 8VDL-aligned AF3 minibinder x CIDRalpha1.4 complex
#
# Usage (from repo root):
#   VMDDIR=/Applications/VMD.app/Contents/vmd2/lib \
#   /Applications/VMD.app/Contents/vmd2/lib/vmd_MACOSXARM64 -e pfemp1/af3_callouts38_8vdl/viz/view_complex.tcl
# Optional env overrides:
#   VMD_COMPLEX_PDB=/path/to/DP4_14464_aligned8vdl.pdb
#   VMD_CRYSTAL_PDB=/path/to/8VDL.pdb

set env(TMPDIR) "/tmp"
set complex_pdb "_inbox/callouts38_8vdl_vmd/DP4_15527_aligned8vdl.pdb"
if {[info exists env(VMD_COMPLEX_PDB)] && $env(VMD_COMPLEX_PDB) ne ""} {
    set complex_pdb $env(VMD_COMPLEX_PDB)
}

set crystal_pdb "pfemp1/data/8VDL.pdb"
if {[info exists env(VMD_CRYSTAL_PDB)] && $env(VMD_CRYSTAL_PDB) ne ""} {
    set crystal_pdb $env(VMD_CRYSTAL_PDB)
}

if {![file exists $complex_pdb]} {
    puts "ERROR: Complex PDB not found: $complex_pdb"
    quit
}

mol new $complex_pdb type pdb waitfor all
set molid [molinfo top get id]
mol delrep 0 $molid

set vdl_id -1
if {[file exists $crystal_pdb]} {
    mol new $crystal_pdb type pdb waitfor all
    set vdl_id [molinfo top get id]
    mol delrep 0 $vdl_id
}

# Center both molecules on the AF3 Chain A hotspot triad (F655/F656/E666 = 188/189/199)
set episel [atomselect $molid "chain A and resid 188 189 199"]
if {[$episel num] > 0} {
    set ep_center [measure center $episel weight mass]
    set shift_vec [vecscale -1.0 $ep_center]
    set sel_m [atomselect $molid "all"]
    $sel_m moveby $shift_vec
    $sel_m delete
    if {$vdl_id >= 0} {
        set sel_v [atomselect $vdl_id "all"]
        $sel_v moveby $shift_vec
        $sel_v delete
    }
}
$episel delete

# Orient initial coordinates so the antigen -> minibinder interface sits horizontally facing the viewer
set sel_ca [atomselect $molid "chain A and resid 181 to 211"]
set sel_cb [atomselect $molid "chain B"]
set sel_all_m [atomselect $molid "all"]
if {[$sel_ca num] > 0 && [$sel_cb num] > 0} {
    set c1a [measure center $sel_ca weight mass]
    set c1b [measure center $sel_cb weight mass]
    set rz [transaxis z [expr {-atan2([lindex $c1b 1] - [lindex $c1a 1], [lindex $c1b 0] - [lindex $c1a 0]) * 180.0 / 3.141592653589793}]]
    $sel_all_m move $rz
    if {$vdl_id >= 0} {
        set sel_all_v [atomselect $vdl_id "all"]
        $sel_all_v move $rz
    }
    set c2a [measure center $sel_ca weight mass]
    set c2b [measure center $sel_cb weight mass]
    set ry [transaxis y [expr {atan2([lindex $c2b 2] - [lindex $c2a 2], [lindex $c2b 0] - [lindex $c2a 0]) * 180.0 / 3.141592653589793}]]
    set rx_tilt [transaxis x -18]
    set ry_tilt [transaxis y 16]
    $sel_all_m move $ry
    $sel_all_m move $rx_tilt
    $sel_all_m move $ry_tilt
    if {$vdl_id >= 0} {
        $sel_all_v move $ry
        $sel_all_v move $rx_tilt
        $sel_all_v move $ry_tilt
        $sel_all_v delete
    }
}
$sel_ca delete
$sel_cb delete
$sel_all_m delete

# Display and hardware GLSL shading setup
catch {display rendermode GLSL}
catch {display projection Orthographic}
catch {display depthcue off}
catch {display antialias on}
catch {display ambientocclusion on}
catch {display aoambient 0.82}
catch {display aodirect 0.28}
catch {display shadows on}
catch {axes location Off}
catch {color Display Background white}

# Custom publication color palette (replaces harsh primary RGB defaults)
catch {color change rgb 6  0.66 0.72 0.79} ;# silver/slate: antigen body
catch {color change rgb 3  0.90 0.66 0.26} ;# warm amber-ochre: 651-670 cleft
catch {color change rgb 1  0.80 0.15 0.21} ;# deep crimson: F655/F656/E666 hotspots
catch {color change rgb 7  0.14 0.58 0.43} ;# deep emerald: minibinder backbone
catch {color change rgb 12 0.20 0.66 0.49} ;# sage-emerald: minibinder contact carbons
catch {color change rgb 15 0.45 0.62 0.84} ;# muted periwinkle: crystal Fab C7
catch {color change rgb 2  0.48 0.50 0.54} ;# charcoal-gray: crystal 8VDL Chain C

# Element palette for binder interface side chains (emerald C, cobalt N, coral O)
catch {color Element C lime}
catch {color Element O red2}
catch {color Element N blue2}
catch {color change rgb [colorinfo index lime]  0.20 0.66 0.49}
catch {color change rgb [colorinfo index red2]  0.88 0.24 0.20}
catch {color change rgb [colorinfo index blue2] 0.20 0.44 0.82}

# Materials: opaque matte scaffolds (avoids OpenGL ribbon alpha-sorting artifacts) + soft pocket glass
catch {material change opacity Transparent 0.30}
catch {material change opacity AOShiny 1.0}
if {[lsearch -exact [material list] PocketGlass] < 0} {
    catch {material add PocketGlass copy Transparent}
}
catch {material change ambient   PocketGlass 0.80}
catch {material change diffuse   PocketGlass 0.72}
catch {material change specular  PocketGlass 0.12}
catch {material change shininess PocketGlass 0.20}
catch {material change opacity   PocketGlass 0.18}

# 1) Full continuous antigen scaffold (Chain A, unbroken helix splines): opaque matte slate NewCartoon
mol representation NewCartoon 0.30 32.0 4.1 0
mol selection "chain A"
mol color ColorID 6
catch {mol material AOChalky}
mol addrep $molid

# 2) Continuous 651-670 EB/EBS cleft (Chain A 184-203, slightly wider so it overlays cleanly with zero spline gaps): warm ochre NewCartoon
mol representation NewCartoon 0.315 32.0 4.1 0
mol selection "chain A and resid 184 to 203"
mol color ColorID 3
catch {mol material AOChalky}
mol addrep $molid

# 3) Core hotspot triad side chains + backbone trace (F655/F656/E666 = Chain A 188/189/199): deep crimson Licorice
mol representation Licorice 0.28 28.0 28.0
mol selection "chain A and resid 188 189 199 and noh and (sidechain or name CA)"
mol color ColorID 1
catch {mol material AOShiny}
mol addrep $molid

# 4) Subtle translucent antigen pocket surface around the binding groove (toggleable in VMD Main)
mol representation QuickSurf 1.0 0.5 0.7 2.0
mol selection "chain A and (same residue as within 8.5 of (chain A and resid 188 189 199))"
mol color ColorID 6
catch {mol material PocketGlass}
mol addrep $molid

# 6) Minibinder scaffold (Chain B): deep emerald matte NewCartoon
mol representation NewCartoon 0.31 30.0 4.1 0
mol selection "chain B"
mol color ColorID 7
catch {mol material AOChalky}
mol addrep $molid

# 7) Minibinder hotspot-contacting side chains (< 4.5 A, anchored at CA, Element-colored N/O): Licorice
mol representation Licorice 0.23 28.0 28.0
mol selection "chain B and noh and (sidechain or name CA) and (same residue as within 4.5 of (chain A and resid 188 189 199))"
mol color Element
catch {mol material AOShiny}
mol addrep $molid

# Optional crystal 8VDL reference (hidden by default; toggle D in VMD Main)
if {$vdl_id >= 0} {
    mol representation NewCartoon 0.26 26.0 4.1 0
    mol selection "chain C and protein"
    mol color ColorID 2
    catch {mol material Transparent}
    mol addrep $vdl_id

    mol representation NewCartoon 0.26 26.0 4.1 0
    mol selection "chain H L and protein"
    mol color ColorID 15
    catch {mol material Transparent}
    mol addrep $vdl_id

    mol off $vdl_id
}

mol top $molid
display resetview
scale by 1.45
display update

puts ""
puts "Loaded VMD view for: $complex_pdb"
puts "  Crimson NewCartoon + Licorice  : Hotspots F655, F656, E666 (Chain A 188, 189, 199)"
puts "  Warm Ochre NewCartoon          : Flanking 651-670 EB/EBS cleft (Chain A 184-203)"
puts "  Slate Matte NewCartoon         : CIDRalpha1.4 antigen scaffold (Chain A)"
puts "  Translucent PocketGlass Surface: Local binding groove around triad (Rep 5, toggleable)"
puts "  Emerald NewCartoon + Licorice  : Minibinder (Chain B) + triad contacts (N=blue, O=coral)"
if {$vdl_id >= 0} {
    puts "  Crystal 8VDL (Chain C + Fab C7) loaded as mol $vdl_id (toggled OFF; click D in VMD Main)"
}
puts ""
