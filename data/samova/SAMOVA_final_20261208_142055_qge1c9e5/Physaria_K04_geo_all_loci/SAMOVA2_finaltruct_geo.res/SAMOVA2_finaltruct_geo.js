
USETEXTLINKS = 1
STARTALLOPEN = 0
WRAPTEXT = 1
PRESERVESTATE = 0
HIGHLIGHT = 1
ICONPATH = 'file:////pg4__u97be5z/'    //change if the gif's folder is a subfolder, for example: 'images/'

foldersTree = gFld("<i>ARLEQUIN RESULTS (SAMOVA2_finaltruct_geo.arp)</i>", "")
insDoc(foldersTree, gLnk("R", "Arlequin log file", "Arlequin_log.txt"))
	aux1 = insFld(foldersTree, gFld("Run of 08/12/26 at 14:21:00", "SAMOVA2_finaltruct_geo.htm#08_12_26at14_21_00"))
	insDoc(aux1, gLnk("R", "Settings", "SAMOVA2_finaltruct_geo.htm#08_12_26at14_21_00_run_information"))
		aux2 = insFld(aux1, gFld("Genetic structure (samp=pop)", "SAMOVA2_finaltruct_geo.htm#08_12_26at14_21_00_pop_gen_struct"))
		insDoc(aux2, gLnk("R", "AMOVA", "SAMOVA2_finaltruct_geo.htm#08_12_26at14_21_00_pop_amova"))
