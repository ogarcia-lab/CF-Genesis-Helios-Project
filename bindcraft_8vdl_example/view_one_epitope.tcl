# view_one_epitope.tcl
# Run with:
#   vmd -e view_one_epitope.tcl

# -----------------------
# User settings
# -----------------------

set pdb_pattern "*.pdb"
set target_chain "A"
set binder_chain "B"
# Conserved EPCR-binding hotspots (Reyes et al. 2024): FF motif F655/F656 + E666.
# In this BindCraft output, chain A resid = 8VDL chain C resid - 574, so
# 655/656/666 -> chain A 81/82/92. (Was previously "80 81 92", off by one on the FF pair.)
set epitope_resids "81 82 92"

# View tuning
set z_rotation_deg 180
set zoom_factor 1.85

# -----------------------
# Find first PDB
# -----------------------

set pdbs [lsort [glob -nocomplain $pdb_pattern]]

if {[llength $pdbs] == 0} {
    puts "ERROR: No PDB files found matching $pdb_pattern"
    quit
}

set pdb [lindex $pdbs 0]
puts "Loading first PDB: $pdb"

# -----------------------
# Load molecule
# -----------------------

mol new $pdb type pdb waitfor all
set molid [molinfo top get id]

# -----------------------
# Remove default rep
# -----------------------

mol delrep 0 $molid

# -----------------------
# Center on epitope residues
# -----------------------

set episel [atomselect $molid "chain $target_chain and resid $epitope_resids"]

if {[$episel num] == 0} {
    puts "WARNING: Epitope selection is empty:"
    puts "  chain $target_chain and resid $epitope_resids"
    puts "Skipping epitope centering."
} else {
    set ep_center [measure center $episel weight mass]
    set shift_vec [vecscale -1.0 $ep_center]

    puts "Epitope center before recentering: $ep_center"
    puts "Shifting molecule by: $shift_vec"

    set allsel [atomselect $molid "all"]
    $allsel moveby $shift_vec
    $allsel delete
}

$episel delete

# -----------------------
# Display settings
# -----------------------

display projection Orthographic
display depthcue off
display ambientocclusion on
display shadows on
axes location Off
color Display Background white

material change opacity Transparent 0.28
material change opacity AOShiny 1.0

# -----------------------
# Representations
# -----------------------

# 1) Chain A excluding epitope residues: transparent cartoon
mol representation NewCartoon
mol selection "chain $target_chain and not resid $epitope_resids"
mol color ColorID 8
mol material Transparent
mol addrep $molid

# 2) Epitope residues: red cartoon
mol representation NewCartoon
mol selection "chain $target_chain and resid $epitope_resids"
mol color ColorID 1
mol material AOShiny
mol addrep $molid

# 3) Epitope residues: licorice colored by residue type
mol representation Licorice 0.32 14.0 14.0
mol selection "chain $target_chain and resid $epitope_resids"
mol color ResType
mol material AOShiny
mol addrep $molid

# 4) Binder chain B: cartoon
mol representation NewCartoon
mol selection "chain $binder_chain"
mol color ColorID 3
mol material AOShiny
mol addrep $molid

# -----------------------
# Initial view
# -----------------------

mol top $molid
display resetview
rotate z by $z_rotation_deg
scale by $zoom_factor
display update

puts ""
puts "Loaded interactive single-structure view for:"
puts "  $pdb"
puts "You can now rotate/zoom manually in the VMD window."
puts ""
