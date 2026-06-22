# view_minibinders_epitope_centered.tcl
# Run interactively:
#   vmd -e view_minibinders_epitope_centered.tcl
#
# Render frames / attempt GIF creation:
#   vmd -e view_minibinders_epitope_centered.tcl -args render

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

set frame_dir "gif_frames"
set gif_name "minibinders.gif"
set delay_cs 80
set cycle_delay_ms 800

# View tuning
set z_rotation_deg 180
set zoom_factor 1.85

# -----------------------
# Find PDBs
# -----------------------

set pdbs [lsort [glob -nocomplain $pdb_pattern]]

if {[llength $pdbs] == 0} {
    puts "ERROR: No PDB files found matching $pdb_pattern"
    quit
}

puts "Found [llength $pdbs] PDB files:"
foreach pdb $pdbs {
    puts "  $pdb"
}

# -----------------------
# Load all molecules
# -----------------------

set molids {}
foreach pdb $pdbs {
    mol new $pdb type pdb waitfor all
    lappend molids [molinfo top get id]
}

# -----------------------
# Align all structures by chain A CA atoms
# -----------------------

set refmol [lindex $molids 0]
set refsel [atomselect $refmol "chain $target_chain and name CA"]

foreach molid $molids {
    set mobsel [atomselect $molid "chain $target_chain and name CA"]
    set allsel [atomselect $molid "all"]

    if {[$mobsel num] != [$refsel num]} {
        puts "WARNING: CA count mismatch for molecule $molid"
        puts "  ref CA count: [$refsel num]"
        puts "  mob CA count: [$mobsel num]"
    }

    set M [measure fit $mobsel $refsel]
    $allsel move $M

    $mobsel delete
    $allsel delete
}
$refsel delete

# -----------------------
# Automatically center on epitope residues
# -----------------------

set episel [atomselect $refmol "chain $target_chain and resid $epitope_resids"]

if {[$episel num] == 0} {
    puts "WARNING: Epitope selection is empty:"
    puts "  chain $target_chain and resid $epitope_resids"
    puts "Skipping epitope centering."
} else {
    set ep_center [measure center $episel weight mass]
    set shift_vec [vecscale -1.0 $ep_center]

    puts "Epitope center before recentering: $ep_center"
    puts "Shifting all molecules by: $shift_vec"

    foreach molid $molids {
        set allsel [atomselect $molid "all"]
        $allsel moveby $shift_vec
        $allsel delete
    }
}

$episel delete

# -----------------------
# Remove default rep(s)
# -----------------------

foreach molid $molids {
    mol delrep 0 $molid
}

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
# Target reps on reference molecule only
# -----------------------

# 1) Chain A excluding epitope residues: transparent cartoon
mol representation NewCartoon
mol selection "chain $target_chain and not resid $epitope_resids"
mol color ColorID 8
mol material Transparent
mol addrep $refmol

# 2) Epitope residues: red cartoon highlight
mol representation NewCartoon
mol selection "chain $target_chain and resid $epitope_resids"
mol color ColorID 1
mol material AOShiny
mol addrep $refmol

# 3) Epitope residues: licorice, colored by residue type
mol representation Licorice 0.32 14.0 14.0
mol selection "chain $target_chain and resid $epitope_resids"
mol color ResType
mol material AOShiny
mol addrep $refmol

# -----------------------
# Binder reps: one binder visible at a time
# -----------------------

set binder_reps {}
set binder_color_ids {0 3 4 5 6 7 9 10 11 12 13 14 15 16 17 18 19 20 21}

set i 0
foreach molid $molids {
    mol representation NewCartoon
    mol selection "chain $binder_chain"
    mol color ColorID [lindex $binder_color_ids [expr {$i % [llength $binder_color_ids]}]]
    mol material AOShiny
    mol addrep $molid

    # For reference mol: reps 0,1,2 are target-related, so binder is rep 3
    # For all other mols: binder is rep 0
    if {$molid == $refmol} {
        set repid 3
    } else {
        set repid 0
    }

    lappend binder_reps [list $molid $repid]
    mol showrep $molid $repid off

    incr i
}

# Show first binder initially
set first_pair [lindex $binder_reps 0]
mol showrep [lindex $first_pair 0] [lindex $first_pair 1] on

# -----------------------
# Initial view
# -----------------------

mol top $refmol
display resetview

# Rotate view around z-axis
rotate z by $z_rotation_deg

# Zoom in around the epitope-centered origin
scale by $zoom_factor

display update

# -----------------------
# Procedures
# -----------------------

proc show_binder {binder_reps idx pdbs} {
    foreach pair $binder_reps {
        mol showrep [lindex $pair 0] [lindex $pair 1] off
    }

    set pair [lindex $binder_reps $idx]
    mol showrep [lindex $pair 0] [lindex $pair 1] on

    puts "Showing design [expr {$idx + 1}] / [llength $binder_reps]: [file tail [lindex $pdbs $idx]]"
    display update
}

proc cycle_binders {binder_reps pdbs delay_ms} {
    set n [llength $binder_reps]
    while {1} {
        for {set i 0} {$i < $n} {incr i} {
            show_binder $binder_reps $i $pdbs
            after $delay_ms
        }
    }
}

# -----------------------
# Render mode?
# -----------------------

set render_mode 0
if {$argc > 0} {
    if {[lindex $argv 0] == "render"} {
        set render_mode 1
    }
}

if {$render_mode} {
    file mkdir $frame_dir

    set n [llength $binder_reps]
    for {set i 0} {$i < $n} {incr i} {
        show_binder $binder_reps $i $pdbs
        set frame_file [format "%s/frame_%03d.tga" $frame_dir $i]
        puts "Rendering $frame_file"
        render TachyonInternal $frame_file
    }

    puts ""
    puts "Rendered frames to: $frame_dir"
    puts ""

    if {[catch {
        exec magick -delay $delay_cs -loop 0 $frame_dir/frame_*.tga $gif_name
    } err]} {
        puts "Could not run 'magick'. Trying 'convert'..."
        if {[catch {
            exec convert -delay $delay_cs -loop 0 $frame_dir/frame_*.tga $gif_name
        } err2]} {
            puts "Could not create GIF automatically."
            puts "Frames are still saved in $frame_dir."
            puts "Make the GIF manually with:"
            puts "  magick -delay $delay_cs -loop 0 $frame_dir/frame_*.tga $gif_name"
        } else {
            puts "Created GIF: $gif_name"
        }
    } else {
        puts "Created GIF: $gif_name"
    }

    quit
} else {
    puts ""
    puts "Interactive mode."
    puts "Cycling through binders."
    puts ""
    cycle_binders $binder_reps $pdbs $cycle_delay_ms
}
