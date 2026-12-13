blend_color <- function(color, into, fraction) {
  value <- (1-fraction)*grDevices::col2rgb(color)+fraction*grDevices::col2rgb(into)
  grDevices::rgb(value[1,],value[2,],value[3,],maxColorValue=255)
}

# Unified display roles. Outcome and family colours are never assigned by factor order.
navy="#3C5488"; red="#E64B35"; green="#00A087"; gold="#E69F00"; gray="#B8C2CC"
sky="#4DBBD5"; lavender="#8491B4"; bgdot="#E2E8F0"; slate="#94A3B8"
P=list(five=c(gray,navy,green,gold,red),six=c(navy,sky,green,gold,lavender,slate),comparison=c(red,green))
P$red=red;P$blue=green;P$ink="#223A51";P$outline="#526C83";P$muted="#70859A"
P$response=c(MPR=green,"Non-MPR"=red)
P$grey=gray;P$neutral="#F0F5F9";P$missing="#F1F5F9";P$single=navy;P$pale="#B9E6F1"
P$heat_low="#2B6CB0";P$heat_high=red;P$heat_mid="#FAFCFF"
P$ifn_groups=c(Lower="#A1D9F0",Middle="#489FD0",Upper=navy)
P$families=c(Adventitial=lavender,Alveolar=green,Myo=navy,Unknown=gray)
P$paper_lineages=c(B="#80C1E6",Endo=gold,Epi=sky,Fibro=navy,Mast="#F39B7F",Myeloid=green,NK=lavender,T="#AAB9C8")
P$lineages=P$paper_lineages
P$label_spatial=c(Fibroblasts=navy,"Tumor cells"=sky,"Endothelial cells"=gold,Macrophages=slate,Monocytes=slate,"T cells"=slate,"Mast cells"=slate,"Plasma cells"=slate,"Smooth muscle cells"=slate,Unknown=slate)
P$breast_states=c(CAFs=navy,"fibro-major"=green,"fibro-matrix"=sky,"fibro-prematrix"=lavender)
P$trg=setNames(c("#9EDFE0",green,"#6499C7",navy),as.character(0:3))
P$trg_symbols=setNames(c(21,22,23,24),names(P$trg))
P$patient_window=setNames(c(navy,green,gold,red,sky),as.character(1:5))
P$pathway=c("IFN-α response"=navy,"IFN-γ response"=sky)
P$identity=setNames(c(slate,gray,"#B4D0E2","#8CCDE0",sky,navy),c("author_CAF","RNA_supported","RNA_restricted","RNA_protein","combined_strict","strict_remote"))
P$pdac_patients=setNames(c(navy,green,sky,lavender,"#E69F00"),c("Pt09","Pt10","Pt11","Pt15","Pt20"))
P$pdac_line_types=setNames(c("solid","dashed","dotted","dotdash","longdash"),names(P$pdac_patients))
P$cohorts=c(LUAD_all=sky,LUAD_Myo=navy,Rectal_all=gray)
P$reference_tissue=c(breast=lavender,colorectal=green,lung_reference=navy,ovarian=slate)
P$tracks=c(regression=green,IFN="#4B9CB6",Myo_median_UMI="#919DAD",cell_fraction="#808FB1",imaging_shrinkage="#A29F98")
P$pdac_reference=green
P$negative="#CBD5E1"
P$card_fill="#F1F7FB";P$card_edge="#CBDDE9"
