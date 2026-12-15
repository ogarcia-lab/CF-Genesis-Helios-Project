# render_all38_scenes.tcl -- Batch headless VMD -> Tachyon scene generator for 8VDL-aligned complexes
# Uses an exact right-handed orthonormal basis (+X = pocket -> binder, +Z = antigen core -> triad
# facing camera) so the N-terminal beta-hairpin sits behind the pocket and the F655/F656/E666
# hotspot contacts face the viewer unobstructed at uniform scale across all 38 complexes.
#
# Usage:
#   VMDDIR=/Applications/VMD.app/Contents/vmd2/lib \
#   STRIDE_BIN=/Applications/VMD.app/Contents/vmd2/lib/stride_MACOSXARM64 \
#   /Applications/VMD.app/Contents/vmd2/lib/vmd_MACOSXARM64 \
#     -dispdev text -e render_all38_scenes.tcl -args <in_pdb_dir_or_file> <out_dat_dir> [scale_val]

if {[llength $argv] < 2} {
    puts "usage: vmd -dispdev text -e render_all38_scenes.tcl -args <in_pdb_dir_or_file> <out_dat_dir> \[scale_val\]"
    quit
}

set in_arg  [lindex $argv 0]
set out_dir [lindex $argv 1]
set fixed_scale 0.068
if {[llength $argv] >= 3} {
    set fixed_scale [expr {double([lindex $argv 2])}]
}

file mkdir $out_dir

if {[file isdirectory $in_arg]} {
    set pdb_list [lsort [glob -nocomplain [file join $in_arg "*_aligned8vdl.pdb"]]]
} else {
    set pdb_list [list $in_arg]
}

if {[llength $pdb_list] == 0} {
    puts "ERROR: No PDBs found for $in_arg"
    quit
}

# Global display, AO, shadow, and publication color palette setup
catch {display projection Orthographic}
catch {display depthcue off}
catch {display ambientocclusion on}
catch {display aoambient 0.82}
catch {display aodirect 0.28}
catch {display shadows on}
catch {color Display Background white}
catch {axes location Off}

catch {color change rgb 6  0.66 0.72 0.79} ;# cool steel-slate: CIDRalpha1.4 scaffold
catch {color change rgb 3  0.90 0.66 0.26} ;# warm amber-ochre: 651-670 EB/EBS cleft
catch {color change rgb 1  0.80 0.15 0.21} ;# deep crimson: F655, F656, E666 hotspots
catch {color change rgb 7  0.14 0.58 0.43} ;# deep emerald: minibinder backbone
catch {color Element C lime}
catch {color Element O red2}
catch {color Element N blue2}
catch {color change rgb [colorinfo index lime]  0.20 0.66 0.49}
catch {color change rgb [colorinfo index red2]  0.88 0.24 0.20}
catch {color change rgb [colorinfo index blue2] 0.20 0.44 0.82}

# Build ONE canonical right-handed crystal-frame rotation matrix from DP4_15527 (or first PDB):
#   +X = EB/EBS pocket -> minibinder
#   +Z = antigen core (1..160) -> hotspot triad (188,189,199), pointing straight toward the viewer
#   +Y = +Z x +X
set ref_pdb [lindex $pdb_list 0]
foreach p $pdb_list {
    if {[string match "*DP4_15527*" $p]} {
        set ref_pdb $p
        break
    }
}

mol new $ref_pdb type pdb waitfor all
set ref_id [molinfo top get id]
set s_eb   [atomselect $ref_id "chain A and resid 181 to 211"]
set s_mb   [atomselect $ref_id "chain B"]
set s_core [atomselect $ref_id "chain A and resid 1 to 160"]
set s_tri  [atomselect $ref_id "chain A and resid 188 189 199"]

set c_eb   [measure center $s_eb   weight mass]
set c_mb   [measure center $s_mb   weight mass]
set c_core [measure center $s_core weight mass]
set c_tri  [measure center $s_tri  weight mass]

set u [vecnorm [vecsub $c_mb $c_eb]]
set v_open [vecsub $c_tri $c_core]
set proj [vecscale [vecdot $v_open $u] $u]
set w [vecnorm [vecsub $v_open $proj]]
set y [vecnorm [veccross $w $u]]

set basis_rot [list \
    [list [lindex $u 0] [lindex $u 1] [lindex $u 2] 0.0] \
    [list [lindex $y 0] [lindex $y 1] [lindex $y 2] 0.0] \
    [list [lindex $w 0] [lindex $w 1] [lindex $w 2] 0.0] \
    {0.0 0.0 0.0 1.0} \
]
# Gentle 12-deg tilt for 3D helical depth while keeping the binding cleft wide open to the camera
set canon_rot [transmult [transaxis x 10] [transmult [transaxis y -12] $basis_rot]]

$s_eb delete
$s_mb delete
$s_core delete
$s_tri delete
mol delete $ref_id

set id_rot { {1 0 0 0} {0 1 0 0} {0 0 1 0} {0 0 0 1} }
set sc_mat [list [list $fixed_scale 0 0 0] [list 0 $fixed_scale 0 0] [list 0 0 $fixed_scale 0] {0 0 0 1}]

foreach pdb $pdb_list {
    set base [file rootname [file tail $pdb]]
    regsub {_aligned8vdl$} $base "" design_id
    set out_dat [file join $out_dir "${design_id}.dat"]

    mol new $pdb type pdb waitfor all
    set mid [molinfo top get id]
    mol delrep 0 $mid

    set sall [atomselect $mid "all"]
    $sall move $canon_rot

    # Center camera strictly on the binding interface midpoint (core triad + contacting binder side)
    set stri [atomselect $mid "chain A and resid 188 189 199"]
    set siface [atomselect $mid "chain B and (same residue as within 5.5 of (chain A and resid 184 to 206))"]
    set c_tri_m [measure center $stri weight mass]
    if {[$siface num] > 0} {
        set c_if [measure center $siface weight mass]
    } else {
        set sb [atomselect $mid "chain B"]
        set c_if [measure center $sb weight mass]
        $sb delete
    }
    set focus [vecscale 0.5 [vecadd $c_tri_m $c_if]]
    $sall moveby [vecscale -1.0 $focus]

    # 1) Full continuous CIDRalpha1.4 scaffold (Chain A): matte slate NewCartoon
    mol representation NewCartoon 0.30 15.0 4.1 0
    mol color ColorID 6
    mol selection {chain A}
    catch {mol material AOChalky}
    mol addrep $mid

    # 2) Continuous 651-670 EB/EBS cleft (Chain A 184-203): warm ochre NewCartoon
    mol representation NewCartoon 0.315 15.0 4.1 0
    mol color ColorID 3
    mol selection {chain A and resid 184 to 203}
    catch {mol material AOChalky}
    mol addrep $mid

    # 3) Core hotspot triad F655/F656/E666 (Chain A 188/189/199): deep crimson Licorice
    mol representation Licorice 0.34 18.0 18.0
    mol color ColorID 1
    mol selection {chain A and resid 188 189 199 and noh and (sidechain or name CA)}
    catch {mol material AOShiny}
    mol addrep $mid

    # 4) Minibinder scaffold (Chain B): deep emerald matte NewCartoon
    mol representation NewCartoon 0.31 15.0 4.1 0
    mol color ColorID 7
    mol selection {chain B}
    catch {mol material AOChalky}
    mol addrep $mid

    # 5) Minibinder interface residues (< 4.5 A of triad): Element-colored Licorice (N=cobalt, O=coral, C=emerald)
    mol representation Licorice 0.27 18.0 18.0
    mol color Element
    mol selection {chain B and noh and (sidechain or name CA) and (same residue as within 4.5 of (chain A and resid 188 189 199))}
    catch {mol material AOShiny}
    mol addrep $mid

    catch {display resetview}
    molinfo $mid set {center_matrix} [list $id_rot]
    molinfo $mid set {rotate_matrix} [list $id_rot]
    molinfo $mid set {scale_matrix}  [list $sc_mat]

    render Tachyon $out_dat

    $stri delete
    $siface delete
    $sall delete
    mol delete $mid
    puts "Wrote scene: $out_dat"
}

puts "Done writing [llength $pdb_list] Tachyon scenes to $out_dir"
quit
