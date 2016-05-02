#  NICHOLAS CORPUZ

# Supplementary information for: Structural DNA assembly protocol for A Two-Tile Array Constructed from Paranemic Crossover DNA
Copyright (C) 2016 Nicholas J. Corpuz

# ## Contains script for the visualization of DNA nanotechnology, Hoogosteen Base pairing DNA, calculating the torsional strain, hydrogen bonding, major groove interactions, watson-crick base pairing, PDB import, Mutagenesis, anti-aliasing, movie rendering, distance, protein alignment, DNA strand alignment, surface rendering, transparency models, fancy helices rendering, and more

`### This program is free software: you can redistribute it and/or modify`
`### it under the terms of the GNU General Public License as published by`
`### the Free Software Foundation, either version 3 of the License, or`
`### (at your option) any later version.`

`### This program is distributed in the hope that it will be useful,`
`### but WITHOUT ANY WARRANTY; without even the implied warranty of`
`### MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the`
`### GNU General Public License for more details.`

`### You should have received a copy of the GNU General Public License`
``### along with this program. If not, see <http://www.gnu.org/licenses/>.``


`# pymol script for looking at B-Form DNA`

`# also contains A and Z helices `



`reinitialize`

`bg_color white`





`load ideal_bdna_gcgcaaatttcgc.pdb, b_dna_1`

`load ideal_bdna_gcgcaaatttcgc.pdb, b_dna_2`

`load ideal_bdna_gcgcaaatttcgc.pdb, stick_b_dna`

`load ideal_bdna_gcgcaaatttcgc.pdb, space_b_dna`



`#-------- carton duplex_1`

`set cartoon_ring_mode=2, b_dna_1`

`hide everything, b_dna_1`

`set cartoon_tube_radius=0.4, b_dna_1`

`show cartoon, b_dna_1`





`#-------- Stick duplex_2`

`show stick, b_dna_2`

`remove /b_dna_2//*/*/O*P`



`#create b_dna, b_dna_1 + b_dna_2`



`#-------- Stick duplex`

`show stick, stick_b_dna`

`color wheat, (stick_b_dna and name C*)`

`color red, (stick_b_dna and name O*)`

`color blue, (stick_b_dna and name N*)`

`color yelloworange, (stick_b_dna and name P)`



`#-------- Space fill duplex`

`show sphere, space_b_dna`

`color wheat, (space_b_dna and name C*)`

`color red, (space_b_dna and name O*)`

`color blue, (space_b_dna and name N*)`

`color yelloworange, (space_b_dna and name P)`

`remove /space_b_dna//C/Y`1/lab`

`remove /space_b_dna//C/X`1/lab`



`#---------------hydrogen bonds----------------`



`distance WC_Hbond, (name O2,N3,N4 and resn C and b_dna_2 ), (name N2,N1,O6 and resn G and b_dna_2 ), 3.1`

`distance WC_Hbond, (name N3,O4 and resn T and b_dna_2 ), (name N1,N6 and resn A and b_dna_2 ), 3.1`

`color black, WC_Hbond`

`hide labels, WC_Hbond`

`set dash_width, 3`

`set dash_gap, 0.4`





`#-------- Label the grooves`

`create maj_groove, resn X and b_dna_1`

`show line, maj_groove`

`label maj_groove, "Major Groove"`



`create min_groove, resn Y and b_dna_1`

`show line, min_groove`

`label min_groove, "Minor Groove"`





`set label_size, -1.0`

`set label_color, magenta, min_groove`

`set label_color, deepteal, maj_groove`

`set label_outline_color, black`

`set label_shadow_mode, 2`



`#-------- color the duplex bases`



`color red, (resn ADE or resn A) and (b_dna_1 or b_dna_2)`

`color blue, (resn URA or resn U or resn THY or resn T) and (b_dna_1 or b_dna_2)`

`color forest, (resn CYT or resn C) and (b_dna_1 or b_dna_2)`

`color violetpurple, (resn GUA or resn G) and (b_dna_1 or b_dna_2)`



`#-------- color the duplex backbone`

`color yelloworange, (b_dna_1 and name P)`

`color yelloworange, (b_dna_1 and name O5*)`

`color yelloworange, (b_dna_1 and name O3*)`

`color yelloworange, (b_dna_1 and name O1P)`

`color yelloworange, (b_dna_1 and name O2P)`





`#-------- make one strand stick `

`create strand_1_stick, b_dna_1 and resi 1-12 and chain A`

`hide everything, strand_1_stick `

`show stick, strand_1_stick`

`color wheat, (strand_1_stick and name C*)`

`color red, (strand_1_stick and name O*)`

`color blue, (strand_1_stick and name N*)`

`color white, (strand_1_stick and name H*)`

`color yelloworange, (strand_1_stick and name P)`



`#-------- Make the other strand stick`

`create strand_2_stick, b_dna_1 and resi 1-12 and Chain B`

`hide everything, strand_2_stick `

`show stick, strand_2_stick`

`color wheat, (strand_2_stick and name C*)`

`color red, (strand_2_stick and name O*)`

`color blue, (strand_2_stick and name N*)`

`color white, (strand_2_stick and name H*)`

`color yelloworange, (strand_2_stick and name P)`





`#-------- make an A-T base pair`

`create AT_base_pair,/b_dna_1//A/A`4/* or /b_dna_1//B/T`9/*`

`show sticks, AT_base_pair`

`remove name P+O1P+O2P and AT_base_pair`

`color wheat, (AT_base_pair and name C*)`

`color red, (AT_base_pair and name O*)`

`color blue, (AT_base_pair and name N*)`

`color white, (AT_base_pair and name H*)`

`dist hbond_AT, (/b_dna_1//A/A`4/*), (/b_dna_1//B/T`9/*), mode=2`

`color black, hbond_AT`

`set label_size, -0.8, hbond_AT`





`#-------- make a G-C base pair`

`create GC_base_pair, /b_dna_1//A/G`3/* or /b_dna_1//B/C`10/*`

`show sticks, GC_base_pair`

`remove name P+O1P+O2P and GC_base_pair`

`color wheat, (GC_base_pair and name C*)`

`color red, (GC_base_pair and name O*)`

`color blue, (GC_base_pair and name N*)`

`color white, (GC_base_pair and name H*)`

`dist hbond_GC, (/b_dna_1//A/G`3/*), (/b_dna_1//B/C`10/*), mode=2`

`color black, hbond_GC`

`set label_size, -0.8, hbond_GC`



`#-------- load an a-dna helix`

`load ideal_a_dna.pdb, a_dna`

`hide everything, a_dna`

`set cartoon_ring_mode=3, a_dna`

`show cartoon, a_dna`



`#-------- load a z-dna helix`

`load ideal_z_dna.pdb, z_dna`

`hide everything, z_dna`

`set cartoon_ring_mode=3, z_dna`

`show cartoon, z_dna`





`disable all`

`enable b_dna_1`

`enable b_dna_2`

`enable maj_groove`

`enable min_groove`

`enable WC_hbond*`

`remove name lab and b_dna_*`

`remove hydrogens and b_dna_1`

`remove hydrogens and b_dna_2`





`set_view (\`

     `0.688322425,    0.013336160,    0.725283682,\`

     `0.725364685,   -0.001360372,   -0.688371658,\`

    `-0.008193815,    0.999912441,   -0.010609686,\`

    `-0.000003239,    0.000002742,  -67.914283752,\`

     `1.110138893,   -0.088923298,    0.582374036,\`

    `42.429508209,   93.399085999,    0.000000000 )`

`### cut above here and paste into script ### `

`ray`


`### Torsional Analysis#######`
`reinitialize`
`bg_color white`
`set dihedral_size, 1.5`
`set line_width, 6`
`set label_color, black, *`

`load 805.pdb, tetraloop`

`color green, (elem c)`
`color white, (elem o)`
`color yellow, (elem p)`
`color red, (elem n)`
`#`

`# tetraloop`
`hide everything, tetraloop`
`show lines, tetraloop`

`#	alpha`

`dihedral alpha_tor,  (name O3* and resi 804 and tetraloop), (name P and resi 805 and tetraloop), (name O5* and resi 805 and tetraloop),  (name C5* and resi 805 and tetraloop) `

`create alpha_atoms,  (name O3* and resi 804 and tetraloop) or (name P and resi 805 and tetraloop) or (name O5* and resi 805 and tetraloop) or (name C5* and resi 805 and tetraloop) `

`show spheres, alpha_atoms `
`alter alpha_atoms, vdw=0.15`
`alter alpha_atoms and name O5*, vdw=0.25`
`rebuild`
`color black, alpha_tor`

`#----------------------`

`#		beta`

`dihedral beta_tor, (name P and resi 805 and tetraloop), (name O5* and resi 805 and tetraloop),  (name C5* and resi 805 and tetraloop),  (name C4* and resi 805 and tetraloop) `

`create beta_atoms,  (name P and resi 805 and tetraloop) or (name O5* and resi 805 and tetraloop) or (name C5* and resi 805 and tetraloop) or (name C4* and resi 805 and tetraloop) `

`show spheres, beta_atoms `
`alter beta_atoms, vdw=0.15`
`alter beta_atoms and name C5*, vdw=0.25`
`rebuild`
`color black, beta_tor`


`#----------------------`

`#		gamma`

`dihedral gamma_tor, (name O5* and resi 805 and tetraloop), (name C5* and resi 805 and tetraloop), (name C4* and resi 805 and tetraloop), (name C3* and resi 805 and tetraloop) `

`create gamma_atoms, (name O5* and resi 805 and tetraloop) or (name C5* and resi 805 and tetraloop) or (name C4* and resi 805 and tetraloop) or (name C3* and resi 805 and tetraloop) `

`show spheres, gamma_atoms `
`alter gamma_atoms, vdw=0.15`
`alter gamma_atoms and name C4*, vdw=0.25`
`rebuild`
`color black, gamma_tor`

`#----------------------`
`#		delta`

`dihedral delta_tor, (name C5* and resi 805 and tetraloop), (name C4* and resi 805 and tetraloop), (name C3* and resi 805 and tetraloop), (name O3* and resi 805 and tetraloop) `

`create delta_atoms, (name C5* and resi 805 and tetraloop) or (name C4* and resi 805 and tetraloop) or (name C3* and resi 805 and tetraloop) or (name O3* and resi 805 and tetraloop) `

`show spheres, delta_atoms `
`alter delta_atoms, vdw=0.15`
`alter delta_atoms and name C3*, vdw=0.25`
`rebuild`

`color black, delta_tor`

`#----------------------`

`#		epsilon`

`dihedral ep_tor, (name C4* and resi 805 and tetraloop), (name C3* and resi 805 and tetraloop), (name O3* and resi 805 and tetraloop), (name P and resi 806 and tetraloop)    `

`create ep_atoms, (name C4* and resi 805 and tetraloop) or (name C3* and resi 805 and tetraloop) or (name O3* and resi 805 and tetraloop) or (name P and resi 806 and tetraloop)`

`show spheres, ep_atoms `
`alter ep_atoms, vdw=0.15`
`alter ep_atoms and name O3*, vdw=0.25`
`rebuild`

`color black, ep_tor`

`#----------------------`

`hide everything, tetraloop`
`show stick, tetraloop`
`set stick_transparency=0.7, tetraloop`
`set stick_radius, 0.1`

`disable all`
`enable alpha*`


`set_view (\`
    `-0.529671609,    0.846199691,    0.058305930,\`
    `-0.470754832,   -0.350451261,    0.809681833,\`
     `0.705584407,    0.401415050,    0.583975673,\`
    `-0.001110669,    0.000748556,  -10.243294716,\`
   `146.965789795,  163.349105835,  101.204650879,\`
    `-5.982799530,   26.688457489,    0.000000000 )`


`###Triplex script###`

`reinitialize`

`bg_color white`



`# Loren Williams, Georgia Tech`

`# pymol script for DNA triplex`



`load 1GN7.pdb, coords`

`remove hydrogens`

`create strand_1, coords and resi 1-8`

`create strand_2, coords and resi 13-20`

`create strand_3, coords and resi 25-32`



`set cartoon_ring_mode=3, coords`

`set cartoon_tube_radius=0.6, coords`

`hide everything, all`

`show cartoon, coords`

`show stick, strand_*`

`color red, strand_1`

`color blue, strand_2`

`color cyan, strand_3`



`#  make the xyz axis`

`create axis, resn axe`

`show stick, axis`

`label axis and name XT, "X"`

`label axis and name YT, "Y"`

`label axis and name ZT, "Z"`

`set label_color, black, axis `

`delete axis`



`# show triples`



`create triple_TAT, (/coord//A/DT`18/* OR /coord//A/DA`3/* or /coord//A/DT`27/*) AND coords`

`create triple_CGG, (/coord//A/DC`17/* or /coord//A/DG`4/* or coord//A/GN7`28/*) AND coords`



`show stick, triple_*`





`#color red, (resn ADE or resn A) and (coord)`

`#color blue, (resn URA or resn U) and (coord)`

`#color forest, (resn CYT or resn C) and (coord)`

`# color violetpurple, (resn GUA or resn G) and (coord)`









`color wheat, name C* and (triple_*)`

`color red, name O* and (triple_*)`

`color blue, name N* and (triple_*)`

`color yellow, name P* and (triple_*)`







`set label_size, -0.5, HB_*`

`color black, HB_*`





`set_view (\`

     `0.787227929,   -0.344117820,   -0.511719167,\`

    `-0.544939578,    0.000211920,   -0.838477254,\`

     `0.288642973,    0.938928962,   -0.187355757,\`

     `0.000000000,    0.000000000, -138.930130005,\`

     `0.497732162,    1.025531769,    0.349868774,\`

   `125.936737061,  151.923492432,    0.000000000 )`



`disable all`

`enable coord`



`# remove the # from two lines below to make another beautiful figure <----edit`

`# ray 1200,1200`

`# save triplex_1a.png`





