# render_complex.tcl -- Headless VMD -> Tachyon scene renderer for 8VDL-aligned complexes
# Uses NewCartoon with continuous unbroken splines and the refined publication palette.
#
# Usage:
#   VMDDIR=/Applications/VMD.app/Contents/vmd2/lib \
#   STRIDE_BIN=/Applications/VMD.app/Contents/vmd2/lib/stride_MACOSXARM64 \
#   /Applications/VMD.app/Contents/vmd2/lib/vmd_MACOSXARM64 \
#     -dispdev text -e render_complex.tcl -args <aligned_complex.pdb> <out_prefix>

if {[llength $argv] < 2} {
    puts "usage: vmd -dispdev text -e render_complex.tcl -args <aligned_complex.pdb> <out_prefix>"
    quit
}

set struct [lindex $argv 0]
set out_prefix [lindex $argv 1]

mol new $struct type pdb waitfor all
set molid [molinfo top get id]
mol delrep 0 $molid

# Custom publication color palette
catch {color change rgb 6  0.66 0.72 0.79}
catch {color change rgb 3  0.90 0.66 0.26}
catch {color change rgb 1  0.80 0.15 0.21}
catch {color change rgb 7  0.14 0.58 0.43}
catch {color Element C lime}
catch {color Element O red2}
catch {color Element N blue2}
catch {color change rgb [colorinfo index lime]  0.20 0.66 0.49}
catch {color change rgb [colorinfo index red2]  0.88 0.24 0.20}
catch {color change rgb [colorinfo index blue2] 0.20 0.44 0.82}

# 1) Full continuous antigen scaffold (Chain A): matte slate NewCartoon
mol representation NewCartoon 0.30 32.0 4.1 0
mol color ColorID 6
mol selection {chain A}
catch {mol material AOChalky}
mol addrep $molid

# 2) Continuous 651-670 EB/EBS cleft (Chain A 184-203): warm ochre NewCartoon
mol representation NewCartoon 0.315 32.0 4.1 0
mol color ColorID 3
mol selection {chain A and resid 184 to 203}
catch {mol material AOChalky}
mol addrep $molid

# 3) Core hotspot triad F655/F656/E666 (Chain A 188/189/199): deep crimson Licorice
mol representation Licorice 0.28 28.0 28.0
mol color ColorID 1
mol selection {chain A and resid 188 189 199 and noh and (sidechain or name CA)}
catch {mol material AOShiny}
mol addrep $molid

# 4) Minibinder (Chain B): deep emerald matte NewCartoon
mol representation NewCartoon 0.31 32.0 4.1 0
mol color ColorID 7
mol selection {chain B}
catch {mol material AOChalky}
mol addrep $molid

# 5) Minibinder residues within 4.5 A of hotspot triad: Element-colored Licorice
mol representation Licorice 0.23 28.0 28.0
mol color Element
mol selection {chain B and noh and (sidechain or name CA) and (same residue as within 4.5 of (chain A and resid 188 189 199))}
catch {mol material AOShiny}
mol addrep $molid

# Display and lighting setup
catch {display projection Orthographic}
catch {display depthcue off}
catch {display ambientocclusion on}
catch {display aoambient 0.82}
catch {display aodirect 0.28}
catch {display shadows on}
catch {color Display Background white}
catch {axes location Off}

# Orient coordinates before resetview so Chain A -> Chain B sits horizontally
set sel_a [atomselect $molid "chain A"]
set sel_b [atomselect $molid "chain B"]
set sel_all [atomselect $molid "all"]

set ca [measure center $sel_a weight mass]
set cb [measure center $sel_b weight mass]
set all_c [measure center $sel_all weight mass]
$sel_all moveby [vecscale -1.0 $all_c]

set dx [expr {[lindex $cb 0] - [lindex $ca 0]}]
set dy [expr {[lindex $cb 1] - [lindex $ca 1]}]
set az_deg [expr {-atan2($dy, $dx) * 180.0 / 3.141592653589793}]
$sel_all move [transaxis z $az_deg]

set ca2 [measure center $sel_a weight mass]
set cb2 [measure center $sel_b weight mass]
set dx2 [expr {[lindex $cb2 0] - [lindex $ca2 0]}]
set dz2 [expr {[lindex $cb2 2] - [lindex $ca2 2]}]
set ay_deg [expr {atan2($dz2, $dx2) * 180.0 / 3.141592653589793}]
$sel_all move [transaxis y $ay_deg]
$sel_all move [transaxis x -20]
$sel_all move [transaxis y 15]

catch {display resetview}
render Tachyon "${out_prefix}_front.dat"

$sel_all move [transaxis y 75]
catch {display resetview}
render Tachyon "${out_prefix}_side.dat"

$sel_a delete
$sel_b delete
$sel_all delete
quit
