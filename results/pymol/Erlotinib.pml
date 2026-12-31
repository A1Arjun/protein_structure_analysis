reinitialize
bg_color white
load C:/Users/hp/Downloads/bioinformatics/protein_structure_analysis/results/receptor_H.pdb, protein
load C:/Users/hp/Downloads/bioinformatics/protein_structure_analysis/results/poses/Erlotinib_best.sdf, lig
hide everything
show cartoon, protein
color gray80, protein
show sticks, lig
util.cbay lig
select pocket, byres (protein within 5 of lig)
show sticks, pocket and not hydro
color slate, pocket and elem C
dist hbonds, lig, protein, 3.5, mode=2
color yellow, hbonds
hide labels, hbonds
set cartoon_transparency, 0.5
zoom lig, 8
set ray_shadows, 0
ray 1400, 1000
png C:/Users/hp/Downloads/bioinformatics/protein_structure_analysis/results/pymol/Erlotinib.png, dpi=300
