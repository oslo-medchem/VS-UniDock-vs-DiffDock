# PyMOL Visualization Script for Vina Docking Comparison
# Generated: 2026-03-07 01:31

# Load structures
load /home/farmasi/OneDrive/UiO_OneDrive/PROGRAMS/CLAUDE_productivity/TEST_SKILLS/vina_docking_test/input/receptor_chainR.pdb, receptor
load /home/farmasi/OneDrive/UiO_OneDrive/PROGRAMS/CLAUDE_productivity/TEST_SKILLS/vina_docking_test/input/ligand_FUI.pdb, crystal_ligand
load /home/farmasi/OneDrive/UiO_OneDrive/PROGRAMS/CLAUDE_productivity/TEST_SKILLS/vina_docking_test/without_skill/output.pdbqt, naive_poses
load /home/farmasi/OneDrive/UiO_OneDrive/PROGRAMS/CLAUDE_productivity/TEST_SKILLS/vina_docking_test/with_skill/output.pdbqt, skill_poses

# Style receptor
hide everything, receptor
show cartoon, receptor
color gray80, receptor
set cartoon_transparency, 0.5, receptor

# Style crystal ligand
show sticks, crystal_ligand
color yellow, crystal_ligand
set stick_radius, 0.2, crystal_ligand

# Style docked poses
show sticks, naive_poses
color red, naive_poses
set stick_radius, 0.15, naive_poses

show sticks, skill_poses
color green, skill_poses
set stick_radius, 0.15, skill_poses

# Show only top-ranked pose (state 1) for each
set all_states, 0
set state, 1, naive_poses
set state, 1, skill_poses

# Key binding site residues
select binding_site, receptor and resi 106+109+110+113+201+205+254+257+292
show sticks, binding_site
color cyan, binding_site and elem C
set stick_radius, 0.12, binding_site

# Center view
center crystal_ligand
zoom crystal_ligand, 10

# Labels
set label_size, 14
set label_color, white

# Create scenes
scene naive_vs_crystal, store, Naive (red) vs Crystal (yellow)
set state, 1, naive_poses
hide sticks, skill_poses

scene skill_vs_crystal, store, Skill (green) vs Crystal (yellow)
show sticks, skill_poses
set state, 1, skill_poses
hide sticks, naive_poses

scene all_comparison, store, All three: Crystal (yellow) Naive (red) Skill (green)
show sticks, naive_poses
show sticks, skill_poses

# Set initial view
scene all_comparison, recall

print("=== Docking Comparison Loaded ===")
print("Crystal ligand: yellow")
print("Naive docking:  red")
print("Skill docking:  green")
print("Use scene menu to switch views")
