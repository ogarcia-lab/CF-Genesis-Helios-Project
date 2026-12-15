# render_interface_closeup.tcl -- Render two Tachyon scenes for an 8VDL-aligned complex:
#   1) <out_prefix>_closeup.dat    (cropped Chain A 175-215 + Chain B so resetview zooms on the pocket)
#   2) <out_prefix>_fab_overlay.dat (full complex + aligned crystal 8VDL Fab C7 in transparent periwinkle)
#
# Usage:
#   VMDDIR=/Applications/VMD.app/Contents/vmd2/lib \
#   STRIDE_BIN=/Applications/VMD.app/Contents/vmd2/lib/stride_MACOSXARM64 \
#   /Applications/VMD.app/Contents/vmd2/lib/vmd_MACOSXARM64 \
#     -dispdev text -e render_interface_closeup.tcl -args <aligned_complex.pdb> <crystal_8vdl.pdb> <out_prefix>

if {[llength $argv] < 3} {
    puts "usage: vmd -dispdev text -e render_interface_closeup.tcl -args <complex.pdb> <8vdl.pdb> <out_prefix>"
    quit
}

set complex_pdb [lindex $argv 0]
set crystal_pdb [lindex $argv 1]
set out_prefix  [lindex $argv 2]

catch {display projection Orthographic}
catch {display depthcue off}
catch {display ambientocclusion on}
catch {display aoambient 0.82}
catch {display aodirect 0.28}
catch {display shadows on}
catch {color Display Background white}
catch {axes location Off}
catch {material change opacity Transparent 0.30}

catch {color change rgb 6  0.66 0.72 0.79}
catch {color change rgb 3  0.90 0.66 0.26}
catch {color change rgb 1  0.80 0.15 0.21}
catch {color change rgb 7  0.14 0.58 0.43}
catch {color change rgb 15 0.45 0.62 0.84}
catch {color change rgb 2  0.48 0.50 0.54}
catch {color Element C lime}
catch {color Element O red2}
catch {color Element N blue2}
catch {color change rgb [colorinfo index lime]  0.20 0.66 0.49}
catch {color change rgb [colorinfo index red2]  0.88 0.24 0.20}
catch {color change rgb [colorinfo index blue2] 0.20 0.44 0.82}

# --- Panel 1: Cropped interface close-up ---
set crop_pdb "${out_prefix}_crop_tmp.pdb"
mol new $complex_pdb type pdb waitfor all
set full_id [molinfo top get id]
set crop_sel [atomselect $full_id "(chain A and resid 175 to 215) or chain B"]
$crop_sel writepdb $crop_pdb
$crop_sel delete
mol delete $full_id

mol new $crop_pdb type pdb waitfor all
set crop_id [molinfo top get id]
mol delrep 0 $crop_id

mol representation NewCartoon 0.30 32.0 4.1 0
mol color ColorID 6
mol selection {chain A}
catch {mol material AOChalky}
mol addrep $crop_id

mol representation NewCartoon 0.315 32.0 4.1 0
mol color ColorID 3
mol selection {chain A and resid 184 to 203}
catch {mol material AOChalky}
mol addrep $crop_id

mol representation Licorice 0.28 28.0 28.0
mol color ColorID 1
mol selection {chain A and resid 188 189 199 and noh and (sidechain or name CA)}
catch {mol material AOShiny}
mol addrep $crop_id

mol representation NewCartoon 0.31 32.0 4.1 0
mol color ColorID 7
mol selection {chain B}
catch {mol material AOChalky}
mol addrep $crop_id

mol representation Licorice 0.23 28.0 28.0
mol color Element
mol selection {chain B and noh and (sidechain or name CA) and (same residue as within 4.5 of (chain A and resid 188 189 199))}
catch {mol material AOShiny}
mol addrep $crop_id

set sel_a [atomselect $crop_id "chain A"]
set sel_b [atomselect $crop_id "chain B"]
set sel_all [atomselect $crop_id "all"]
$sel_all moveby [vecscale -1.0 [measure center $sel_all weight mass]]
set ca [measure center $sel_a weight mass]
set cb [measure center $sel_b weight mass]
set dx [expr {[lindex $cb 0] - [lindex $ca 0]}]
set dy [expr {[lindex $cb 1] - [lindex $ca 1]}]
$sel_all move [transaxis z [expr {-atan2($dy, $dx) * 180.0 / 3.141592653589793}]]
set ca2 [measure center $sel_a weight mass]
set cb2 [measure center $sel_b weight mass]
set dx2 [expr {[lindex $cb2 0] - [lindex $ca2 0]}]
set dz2 [expr {[lindex $cb2 2] - [lindex $ca2 2]}]
$sel_all move [transaxis y [expr {atan2($dz2, $dx2) * 180.0 / 3.141592653589793}]]
$sel_all move [transaxis x -20]
$sel_all move [transaxis y 18]

catch {display resetview}
render Tachyon "${out_prefix}_closeup.dat"

$sel_a delete
$sel_b delete
$sel_all delete
mol delete $crop_id
file delete -force $crop_pdb

# --- Panel 2: Full complex + crystal 8VDL Fab C7 competition overlay ---
mol new $complex_pdb type pdb waitfor all
set comp_id [molinfo top get id]
mol delrep 0 $comp_id

mol new $crystal_pdb type pdb waitfor all
set vdl_id [molinfo top get id]
mol delrep 0 $vdl_id

mol representation NewCartoon 0.30 32.0 4.1 0
mol color ColorID 6
mol selection {chain A}
catch {mol material AOChalky}
mol addrep $comp_id

mol representation NewCartoon 0.315 32.0 4.1 0
mol color ColorID 3
mol selection {chain A and resid 184 to 203}
catch {mol material AOChalky}
mol addrep $comp_id

mol representation Licorice 0.28 28.0 28.0
mol color ColorID 1
mol selection {chain A and resid 188 189 199 and noh and (sidechain or name CA)}
catch {mol material AOShiny}
mol addrep $comp_id

mol representation NewCartoon 0.31 32.0 4.1 0
mol color ColorID 7
mol selection {chain B}
catch {mol material AOShiny}
mol addrep $comp_id

mol representation NewCartoon 0.25 28.0 4.1 0
mol color ColorID 2
mol selection {chain C and protein}
catch {mol material Transparent}
mol addrep $vdl_id

mol representation NewCartoon 0.26 28.0 4.1 0
mol color ColorID 15
mol selection {chain H L and protein}
catch {mol material Transparent}
mol addrep $vdl_id

set sel_ca [atomselect $comp_id "chain A"]
set sel_cb [atomselect $comp_id "chain B"]
set sel_comp [atomselect $comp_id "all"]
set sel_vdl [atomselect $vdl_id "all"]
set shift0 [vecscale -1.0 [measure center $sel_comp weight mass]]
$sel_comp moveby $shift0
$sel_vdl  moveby $shift0

set c1a [measure center $sel_ca weight mass]
set c1b [measure center $sel_cb weight mass]
set rz [transaxis z [expr {-atan2([lindex $c1b 1] - [lindex $c1a 1], [lindex $c1b 0] - [lindex $c1a 0]) * 180.0 / 3.141592653589793}]]
$sel_comp move $rz
$sel_vdl  move $rz

set c2a [measure center $sel_ca weight mass]
set c2b [measure center $sel_cb weight mass]
set ry [transaxis y [expr {atan2([lindex $c2b 2] - [lindex $c2a 2], [lindex $c2b 0] - [lindex $c2a 0]) * 180.0 / 3.141592653589793}]]
$sel_comp move $ry
$sel_vdl  move $ry

set rx [transaxis x -20]
set ry2 [transaxis y 15]
$sel_comp move $rx
$sel_vdl  move $rx
$sel_comp move $ry2
$sel_vdl  move $ry2

catch {display resetview}
render Tachyon "${out_prefix}_fab_overlay.dat"

$sel_ca delete
$sel_cb delete
$sel_comp delete
$sel_vdl delete
quit
