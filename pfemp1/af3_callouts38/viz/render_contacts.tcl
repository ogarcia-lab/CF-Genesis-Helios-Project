# render_contacts.tcl -- 3-panel comparison of where the minibinders land on CIDRa1.4.
#
# Panels must be COMPARABLE, so this does two things the one-structure recipe does not:
#   1. superposes chain A (the antigen) of every complex onto the first, with `measure fit` --
#      AF3 predicts each complex in its own frame, so without this the panels share no axes.
#   2. sets the view ONCE from the union of all three (every molecule loaded and visible), then
#      renders each panel by hiding the other two. Same camera, same zoom, so binder positions
#      can be read against each other -- and the off-epitope binder stays in frame instead of
#      being cropped out of its own panel.
#
# Orientation is applied to the COORDINATES (not the view): the epitope centroid is rotated to
# face the camera, by mapping (epitope centroid - antigen centroid) onto +z. Rotating the view
# instead pushes an elongated complex off the fixed render canvas and clips it.
#
# Numbering: panel/Latent-X scheme -- epitope chain A 184-203, core hotspots 188/189/199
# (= 8VDL chain C 651-670 and F655/F656/E666, offset -467). See the repo CLAUDE.md.
#
# Usage:
#   vmd -dispdev text -e render_contacts.tcl -args <out_prefix> <in1.pdb> <in2.pdb> ...

set argv_local $argv
set out_prefix [lindex $argv_local 0]
set infiles    [lrange $argv_local 1 end]

set EPI  "184 to 203"
set CORE "188 189 199"

# Fail loudly if the Tcl init scripts never loaded -- a wrong VMDDIR leaves transaxis/transmult
# undefined and every coordinate rotation then silently does nothing (see the skill's gotchas).
if {[info commands transaxis] eq "" || [info commands transvecinv] eq ""} {
    puts "FATAL: transaxis/transvecinv undefined -- VMDDIR is wrong, rotations would be silent no-ops"
    quit 1
}

# ---- load ------------------------------------------------------------------
set mols {}
foreach f $infiles {
    set m [mol new $f type pdb waitfor all]
    lappend mols $m
    mol delrep 0 $m
}
puts "loaded [llength $mols] molecules"

# ---- 1. superpose chain A of each onto the first ----------------------------
set ref [atomselect [lindex $mols 0] "chain A and name CA"]
foreach m [lrange $mols 1 end] {
    set sel [atomselect $m "chain A and name CA"]
    if {[$sel num] != [$ref num]} {
        puts "FATAL: chain A CA count differs ([$sel num] vs [$ref num]) -- cannot superpose"
        quit 1
    }
    set all [atomselect $m all]
    $all move [measure fit $sel $ref]
    set rms [measure rmsd $sel $ref]
    puts [format "  mol %d chain-A RMSD to ref after fit: %.2f A" $m $rms]
    $sel delete; $all delete
}

# ---- 2. rotate coordinates so the epitope faces the camera -----------------
set ag  [atomselect [lindex $mols 0] "chain A"]
set epi [atomselect [lindex $mols 0] "chain A and resid $EPI"]
set c_ag  [measure center $ag]
set c_epi [measure center $epi]
set v {}
foreach a $c_epi b $c_ag { lappend v [expr {$a - $b}] }
puts "epitope-outward vector: $v"
# transvecinv puts $v on +x; a -90 deg turn about y then carries +x to +z (toward the viewer)
set M [transmult [transaxis y -90] [transvecinv $v]]
foreach m $mols {
    set all [atomselect $m all]
    $all move $M
    $all delete
}
$ag delete; $epi delete

# ---- 3. representations ----------------------------------------------------
# `mol representation/color/selection/material` do NOT take a trailing molid -- passing one makes
# VMD read "AOChalky 2" as the material name, fall back to Opaque, and reject the style outright.
# Add the rep, then address it by (repid, molid) with the mod* commands.
proc add_rep {m style color sel mat} {
    mol addrep $m
    set r [expr {[molinfo $m get numreps] - 1}]
    mol modstyle    $r $m $style
    mol modcolor    $r $m $color
    mol modselect   $r $m $sel
    mol modmaterial $r $m $mat
}

# VIZ_MODE=plddt colours BOTH chains by per-residue AF3 confidence (carried into the PDB B-factor
# by cif_to_pdb.py) on a fixed 0-100 scale, which is the only honest way to show these complexes:
# the binder is confidently folded and the antigen is not, and a flat-coloured cartoon hides that.
set mode $::env(VIZ_MODE)
if {$mode eq "plddt"} {
    catch {color scale method BWR}
    foreach m $mols {
        add_rep $m "NewCartoon 0.30 12 4.1" "Beta" "chain A" AOChalky
        add_rep $m "NewCartoon 0.32 12 4.1" "Beta" "chain B" AOChalky
        add_rep $m "Licorice 0.26 12 12"    "ColorID 4" "chain A and resid $CORE" AOShiny
        mol scaleminmax $m 0 0.0 100.0
        mol scaleminmax $m 1 0.0 100.0
        puts "mol $m: [molinfo $m get numreps] reps (plddt mode, scale fixed 0-100)"
    }
} else {
    foreach m $mols {
        # antigen: flat silver cartoon, so the coloured highlights carry all the signal
        add_rep $m "NewCartoon 0.30 12 4.1" "ColorID 6" "chain A"                   AOChalky
        # the 20-residue conserved epitope window
        add_rep $m "Licorice 0.22 12 12"    "ColorID 1" "chain A and resid $EPI"    AOShiny
        # the three specified hotspots, as spheres so they read at figure size
        add_rep $m "VDW 0.45 16"            "ColorID 4" "chain A and resid $CORE"   AOShiny
        # the minibinder
        add_rep $m "NewCartoon 0.32 12 4.1" "ColorID 0" "chain B"                   AOChalky
        puts "mol $m: [molinfo $m get numreps] reps"
    }
}

# ---- 4. one camera for all panels -----------------------------------------
catch {axes location off}
catch {color Display Background white}
catch {display projection orthographic}
catch {display depthcue off}
catch {display ambientocclusion on}
catch {display aoambient 0.85}
catch {display aodirect 0.45}
catch {display shadows on}
catch {display resetview}

# ---- 5. render each panel, hiding the others -------------------------------
foreach m $mols {
    foreach n $mols { mol off $n }
    mol on $m
    set scene "${out_prefix}_[molinfo $m get name].dat"
    # strip any directory from the molecule name for the scene filename
    set base [file rootname [file tail [molinfo $m get filename]]]
    set scene "${out_prefix}_${base}.dat"
    render Tachyon $scene
    puts "wrote scene $scene"
}
quit
