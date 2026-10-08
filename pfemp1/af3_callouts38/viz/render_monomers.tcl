# render_monomers.tcl -- one cartoon panel per minibinder, for a contact sheet of the design set.
#
# These are chain B pulled out of the on-target AF3 complexes by extract_binder_chains.py (written
# as chain A in the monomer PDBs). Coloured by SECONDARY STRUCTURE, not by confidence: the question
# a contact sheet answers is "what kinds of fold are these", and all 38 are confidently folded
# (pLDDT 62-92, median 84) so a confidence colouring would be 38 panels of the same red.
#
# Each monomer is framed on its own (`display resetview` per molecule) -- unlike the complex panels,
# there is nothing to compare positionally here, so per-structure framing beats a shared camera.
# Molecules are loaded and deleted one at a time so one VMD session covers all 38 without holding
# 38 structures in memory.
#
# Usage:
#   vmd -dispdev text -e render_monomers.tcl -args <out_dir> <in1.pdb> <in2.pdb> ...

set out_dir [lindex $argv 0]
set infiles [lrange $argv 1 end]

catch {axes location off}
catch {color Display Background white}
catch {display projection orthographic}
catch {display depthcue off}
catch {display ambientocclusion on}
catch {display aoambient 0.80}
catch {display aodirect 0.50}
catch {display shadows on}

foreach f $infiles {
    set m [mol new $f type pdb waitfor all]
    mol delrep 0 $m
    mol addrep $m
    mol modstyle    0 $m "NewCartoon 0.32 14 4.1"
    mol modcolor    0 $m "Structure"
    mol modselect   0 $m "all"
    mol modmaterial 0 $m AOChalky

    catch {display resetview}
    # a mild tilt reads better than a dead-on view for helical bundles
    rotate x by -70
    rotate y by 15

    set base [file rootname [file tail $f]]
    render Tachyon [file join $out_dir "${base}.dat"]
    mol delete $m
}
puts "rendered [llength $infiles] monomer scenes into $out_dir"
quit
