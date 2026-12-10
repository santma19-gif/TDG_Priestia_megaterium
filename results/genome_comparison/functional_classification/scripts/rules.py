"""Categorías y reglas de la clasificación funcional (fase 2, 2026-11-24).

Cada regla: (id, categoria, nivel, subtipo, patron, requiere, campos, nota)
  - nivel: 'directa'   -> función sugerida directamente por el texto
           'general'   -> asociación general con una familia, clase o proceso
           'no_det'    -> el texto indica función no determinada (subtipo)
  - patron/requiere: expresiones regulares (sin distinguir mayúsculas). Si
    'requiere' no está vacío, el texto debe cumplir ambas.
  - campos: N = /product de NCBI (GBFF); D = Description de eggNOG;
            P = Preferred_name de eggNOG (solo se evalúa si D no da categoría).
Las reglas se evalúan en el orden de la lista; la primera que coincide fija la
categoría de ese texto. Varias reglas pueden coincidir (se registran todas).
Origen: muchas expresiones se adaptan de functional_differences/tables/
classification_rules.tsv (2026-11-07); se indica con 'adapt. <regla>'.
"""

GENERIC = {'FUNC_GEN', 'TR_GEN'}

CATEGORIES = [
    # codigo, nombre, definicion, criterio, cambio_respecto_propuesta, equivalente_2026_11_08
    ('TR_CARB', 'Transporte de carbohidratos',
     'Proteínas cuyo texto indica transporte de azúcares, polioles u otros carbohidratos, incluido el sistema PTS.',
     'Texto con PTS o "phosphotransferase system", o término de transporte junto a un carbohidrato nombrado.',
     'Igual a la propuesta.', 'TRANS'),
    ('TR_SOLUT', 'Transporte de otros nutrientes, iones y metabolitos',
     'Transporte cuyo sustrato no glucídico está nombrado: aminoácidos, péptidos, ácidos orgánicos, cofactores, osmolitos, iones o metales.',
     'Término de transporte junto a un sustrato nombrado, o familia de transporte definida por su sustrato (Kef, Trk, FTR1, LysE, BCCT).',
     'Renombrada: añade «iones» porque los transportadores de K+, Zn, Fe y Cd no encajan en «nutrientes».', 'TRANS'),
    ('TR_GEN', 'Transporte sin sustrato especificado y secreción',
     'Transportadores, permeasas, canales o proteínas de unión a soluto cuyo texto no nombra el sustrato, y sistemas de secreción de proteínas.',
     'Término de transporte sin sustrato nombrado (MFS, ABC, EamA, DMT, permease…), o secreción de tipo II o Sec.',
     'Fusión de «Transporte de membrana y sistemas de secreción» con los transportadores sin sustrato: todo el transporte es de membrana, así que la categoría propuesta solapaba con las dos anteriores. Los sistemas de secreción del conjunto son pocos. La conjugación (VirB4/VirD4) se asigna a MOVIL.', 'TRANS'),
    ('MET_CARB', 'Metabolismo de carbohidratos',
     'Enzimas o proteínas cuyo texto nombra un carbohidrato, poliol o intermediario del metabolismo central del carbono como sustrato o ruta.',
     'Nombre de enzima o proteína con sustrato glucídico (glucosidasa, isomerasa de glucuronato, inositol, propanodiol, piruvato quinasa…).',
     'Igual a la propuesta.', 'CARB'),
    ('MET_LIP', 'Metabolismo de lípidos y ácidos grasos',
     'Enzimas cuyo texto nombra ácidos grasos, acil-ACP o CoA, fosfolípidos o lípidos como sustrato.',
     'Texto con fatty acid, acyl carrier, enoyl-ACP, phospholip-, lipase o glycerophosphodiester.',
     'Igual a la propuesta.', 'LIP'),
    ('MET_AA', 'Metabolismo de aminoácidos y compuestos nitrogenados',
     'Enzimas o proteínas cuyo texto nombra un aminoácido, una amina (etanolamina), una amida (formamida) o un osmolito nitrogenado (ectoína) como sustrato o ruta.',
     'Nombre de enzima con sustrato nitrogenado. Las aminotransferasas y las familias de racemasas cuentan como asociación general.',
     'Igual a la propuesta. La etanolamina se incluye aquí como compuesto nitrogenado.', 'AA / OMET'),
    ('MET_NUC', 'Metabolismo de nucleótidos',
     'Enzimas cuyo texto nombra nucleótidos, nucleósidos o bases, o la reducción de ribonucleótidos.',
     'Texto con ribonucleotide, purine, pyrimidine, nucleoside, cytidine, AIR carboxylase, adenylate kinase o Ppx/GppA.',
     'Igual a la propuesta.', 'NUC'),
    ('MET_ENER', 'Metabolismo energético y transferencia de electrones',
     'Portadores de electrones y proteínas redox cuyo texto los identifica como tales: ferredoxina, flavodoxina, centros Fe-S, citocromos o proteína de unión a FMN.',
     'Texto con ferredoxin, flavodoxin, 2Fe-2S, iron-sulfur, BFD, cytochrome o FMN-binding protein. Las oxidorreductasas sin sustrato van a FUNC_GEN.',
     'Renombrada («respiración» → «transferencia de electrones»): en el conjunto no hay complejos respiratorios nombrados, solo portadores de electrones.', 'OMET'),
    ('MET_COF', 'Metabolismo de cofactores, vitaminas y grupos prostéticos',
     'Enzimas cuyo texto nombra la síntesis o el metabolismo de un cofactor, vitamina, quinona o grupo prostético.',
     'Texto con PdxA, molibdopterina, NAD sintasa, pantotenato, menaquinona, ubiquinona, tiamina (síntesis), riboflavina, biotina, hemo o lar.',
     'Igual a la propuesta.', 'COF'),
    ('MET_INORG', 'Metabolismo de compuestos inorgánicos, de fósforo y de azufre',
     'Enzimas cuyo texto nombra compuestos inorgánicos (arseniato, carbonato), fosfonatos o compuestos azufrados (taurina, tiosulfato) como sustrato.',
     'Texto con arsenate, carbonate dehydratase, phosphonate, phn, taurine, TauD, thiosulfate, TQO/DoxD o sulfurtransferase.',
     'Ampliada: añade fósforo (fosfonatos) y azufre (taurina, tiosulfato). En el conjunto aparecen como fuentes de P y S y no encajan en las demás categorías metabólicas.', 'OMET'),
    ('ENVOLT', 'Biosíntesis y modificación de la envoltura celular',
     'Proteínas cuyo texto nombra peptidoglicano, pared celular, ácidos teicoicos, polisacáridos de superficie, antígeno O, azúcares-nucleótido de superficie o anclaje a la pared.',
     'Texto con peptidoglycan, penicillin-binding, amidase de MurNAc, teichoic, polysaccharide biosynthesis, O-antigen, GDP-mannose/fucose, undecaprenyl, LysM o cell wall anchor. Las glicosiltransferasas sin sustrato van a FUNC_GEN.',
     'Renombrada («componentes celulares» → «envoltura celular»): todos los casos son de pared o superficie.', 'PARED'),
    ('REG_TRANS', 'Regulación de la expresión génica',
     'Reguladores transcripcionales, factores sigma, antiterminadores y antirrepresores identificados como tales en el texto.',
     'Texto con transcriptional regulator, sigma factor, HTH, repressor, activator, antiterminator o una familia de reguladores (XRE, MarR, TetR…).',
     'Igual a la propuesta.', 'REG'),
    ('SENAL', 'Señalización y regulación metabólica',
     'Sistemas de dos componentes, segundos mensajeros (c-di-GMP, cAMP) y dominios sensores identificados en el texto.',
     'Texto con histidine kinase, response regulator, two-component, diguanylate cyclase, EAL, GGDEF, cAMP, PAS, ANTAR o RsbR.',
     'Igual a la propuesta.', 'REG'),
    ('ADN', 'Replicación, reparación y recombinación del ADN',
     'Proteínas cuyo texto nombra la replicación, reparación o recombinación del ADN, sin indicar un elemento móvil.',
     'Texto con DNA polymerase, DNA helicase, UvrD, DnaA/DnaD, XerC, DNA repair, damage-inducible, SOS o replication protein.',
     'Igual a la propuesta. Las transposasas e integrasas se separan en MOVIL.', 'INFO'),
    ('TRANSC_TRAD', 'Transcripción y traducción',
     'Maquinaria de transcripción y traducción nombrada en el texto (proteínas ribosómicas, factores de elongación, GreA/GreB, unión a tRNA).',
     'Texto con ribosomal, translation, elongation factor, GreA, tRNA o mRNA.',
     'Igual a la propuesta. Es pequeña, pero biológicamente bien definida.', 'INFO'),
    ('PROT', 'Plegamiento, modificación y degradación de proteínas',
     'Peptidasas, proteasas, chaperonas y enzimas de modificación de proteínas nombradas en el texto.',
     'Texto con peptidase, protease, proteinase, Clp, chaperone, protein folding o protein mannosyltransferase. La mayoría son asociación general: no se nombra el sustrato.',
     'Igual a la propuesta.', 'OTRAS / ESTRES'),
    ('ESTRES', 'Respuesta al estrés, defensa y antagonismo',
     'Proteínas cuyo texto nombra estrés oxidativo, térmico u osmótico, detoxificación, resistencia a antimicrobianos o metales, inmunidad, restricción-modificación o toxinas y bacteriocinas.',
     'Texto con catalase, peroxid-, Hsp, cold shock, mechanosensitive, restriction, toxin, lantibiotic, cytolysin, LXG, immunity protein o resistance.',
     'Ampliada con «antagonismo»: en el conjunto hay toxinas, bacteriocinas e inmunidades que no encajan como «estrés».', 'ESTRES / DEFENSA'),
    ('MOTIL', 'Motilidad, quimiotaxis y funciones asociadas',
     'Flagelo, quimiotaxis y vesículas de gas nombrados en el texto.',
     'Texto con flagell-, chemotaxis, methyl-accepting, motility o gas vesicle.',
     'Igual a la propuesta. Las vesículas de gas se incluyen como función asociada (flotación).', 'MOTIL'),
    ('ESPOR', 'Esporulación y germinación',
     'Proteínas cuyo texto nombra la esporulación, la cubierta de espora o la germinación, incluidos los reguladores Spo0.',
     'Texto con sporulation, Spo0, stage … sporulation, spore coat o germination.',
     'Igual a la propuesta.', 'ESPOR'),
    ('MOVIL', 'Elementos genéticos móviles',
     'Transposasas y secuencias de inserción, integrasas, resolvasas y recombinasas, proteínas de fago, conjugación y movilización, retroelementos y mantenimiento de plásmidos.',
     'Texto con transposase, IS, IstB, DDE, integrase, resolvase, recombinase (salvo XerC/XerD), phage, terminase, portal, capsid, tail, holin, relaxase, Mob, VirB4/VirD4, Tra o reverse transcriptase.',
     'NUEVA. La propuesta no la incluía y estas proteínas son numerosas, sobre todo en los plásmidos de NBRC. Meterlas en «Replicación, reparación y recombinación» habría mezclado la maquinaria cromosómica con el mobiloma.', 'MOVIL'),
    ('DIVERSAS', 'Funciones celulares diversas',
     'Funciones celulares definidas que no encajan en las anteriores: división y segregación del cromosoma, competencia y captación de ADN, y microcompartimentos sin ruta nombrada.',
     'Texto con cell division, chromosome partitioning, FtsK, competence, ComG, DprA, DNA uptake o BMC/microcompartment.',
     'Igual a la propuesta, con una definición acotada para que no funcione como cajón de sastre.', 'INFO / COMP / OMET'),
    ('FUNC_GEN', 'Actividad molecular general sin proceso asignado',
     'El texto nombra una actividad o clase molecular amplia (hidrolasa, metiltransferasa, acetiltransferasa, glicosiltransferasa, oxidorreductasa, quinasa, nucleasa, unión a ADN o ATP) sin sustrato ni proceso.',
     'Coincidencia solo con términos de actividad general. Es una asociación general: no se asigna a ningún proceso.',
     'NUEVA. Separa las proteínas con una actividad general anotada de las de función desconocida, sin forzarlas a un proceso. Aplica la regla 5 de la fase.', 'OTRAS / PARED (glicosiltransferasas)'),
    ('NO_DET', 'Función no determinada',
     'El texto disponible indica función desconocida: proteína hipotética, no caracterizada, dominio de función desconocida (DUF), familia nombrada solo por un identificador o símbolo, o solo localización. También incluye las proteínas sin texto informativo en ninguna fuente.',
     'Reglas ND01–ND05, o ausencia de texto en ambas fuentes.',
     'Corresponde a «Función desconocida o anotación insuficiente».', 'DESC'),
    ('NO_CONCL', 'Clasificación no concluyente',
     'Hay texto informativo, pero no permite una asignación: o ninguna regla se aplica, o las dos fuentes sugieren categorías distintas e incompatibles con el mismo nivel de evidencia.',
     'Texto sin regla aplicable, o discrepancia no resuelta entre NCBI y eggNOG.',
     'NUEVA (separada de NO_DET). Distingue «no se sabe» de «no se puede decidir con estas reglas». Estos casos van a revisión.', '—'),
]

# Pares de categorías que se consideran complementarios: una proteína puede
# participar legítimamente en ambos procesos.
COMPAT = {frozenset(p) for p in [
    ('TR_CARB', 'MET_CARB'), ('TR_SOLUT', 'MET_AA'), ('TR_SOLUT', 'MET_INORG'), ('TR_SOLUT', 'MET_COF'),
    ('TR_SOLUT', 'ESTRES'), ('SENAL', 'REG_TRANS'), ('ESPOR', 'REG_TRANS'), ('ESPOR', 'SENAL'),
    ('ENVOLT', 'MET_CARB'), ('ESTRES', 'REG_TRANS'), ('MOVIL', 'ADN'), ('MOVIL', 'REG_TRANS'),
    ('PROT', 'ESTRES'), ('MET_COF', 'MET_ENER'), ('ADN', 'ESTRES'), ('MET_AA', 'MET_CARB'),
    ('MOTIL', 'SENAL'), ('ENVOLT', 'TR_GEN'), ('MET_AA', 'SENAL'), ('DIVERSAS', 'MET_AA'), ('DIVERSAS', 'ADN'),
]}

T_TRANSP = r'(transport|transporter|permease|symporter|antiporter|importer|uptake|\bABC\b|ATPase|channel|transloca|efflux|exporter)'
CARBS = r'(sugar|carbohydrate|glucose|mannose|galact|fructose|xylose|arabin|ribose|maltose|sucrose|trehalose|lactose|cellobio|glucoside|glucuronate)'
SOLUTES = (r'(amino acid|amino-acid|branched-chain|oligopeptide|peptide|proline|lysine|\bLysE\b|methionine|alanine|glutamate|citrate|'
           r'taurine|thiamine|ethanolamine|betaine|choline|carnitine|\bBCCT\b|potassium|\bKef|\bTrk|zinc|iron|\bFTR1\b|cadmium|heavy metal|'
           r'manganese|magnesium|phosphate|sulfate|nickel|cobalt|copper)')

RULES = [
    # ---- excepción explícita (antes de las reglas de función desconocida)
    ('EXC01', 'TR_GEN', 'general', '', r'Uncharacteri[sz]ed MFS-type transporter', '', 'ND', 'El texto nombra un transportador MFS además de «uncharacterised»'),
    # ---- función no determinada
    ('ND01', 'NO_DET', 'no_det', 'hipotetica', r'^(conserved )?hypothetical protein$|^Hypothetical protein\b', '', 'ND', ''),
    ('ND03', 'NO_DET', 'no_det', 'dominio_funcion_desconocida', r'\bDUF\d+', '', 'ND', 'Dominio de función desconocida (antes que ND02 para conservar el subtipo DUF)'),
    ('ND02', 'NO_DET', 'no_det', 'no_caracterizada', r'uncharacteri[sz]ed|unknown function|\bUPF\d+|^protein conserved in bacteria$|^IMG reference gene$|^group-specific protein$', '', 'ND', ''),
    ('ND04', 'NO_DET', 'no_det', 'solo_localizacion', r'^(putative )?(membrane protein|lipoprotein)$|^membrane$|Psort location|Tiny_TM|^Predicted membrane protein|NDxxF motif lipoprotein', '', 'ND', 'El texto solo indica localización'),
    ('ND06', 'NO_DET', 'no_det', 'solo_simbolo', r'^protein [A-Za-z]{3,4}[A-Z0-9]?$', '', 'N', 'El producto solo da un símbolo génico'),
    ('ND05', 'NO_DET', 'no_det', 'familia_o_dominio_sin_descriptor',
     r'^(TIGR\d+|PRK\d+) family protein$|^Y[a-z]{2,3}[A-Z]?(-like)?( family)? protein$|SMI1 ?/ ?KNR4|SMI1-KNR4|^DJ-1|DJ-1/PfpI|^DinB (family|superfamily)|'
     r'^DinB family protein$|^VOC family|^RDD family|^VanZ family|^MepB|pirin|^cupin|cupin domain|tetratricopeptide repeat|TPR repeat|SH3 domain|'
     r'^HIT domain|^bh protein$|Fur-regulated basic protein|^RES domain|TIR domain|toll/interleukin-1 receptor|Right handed beta helix|PepSY|YPEB|'
     r'^YtkA-like$|SNARE associated|Bacterial PH domain|cystathionine beta-synthase and other|STAS domain|IrrE N-terminal-like|Pfam:DUF|'
     r'Xylose isomerase-like TIM barrel|PLDc_N|zinc ribbon|HI0933-like|^cog cog\d+$|Cysteine-rich CWC|^infection protein$', '', 'ND',
     'Familia, dominio o pliegue nombrado por un identificador, un símbolo o una estructura, sin actividad ni proceso (regla 5)'),
    # ---- adelantadas para resolver solapamientos
    ('ADN00', 'ADN', 'directa', '', r'\bXer[CD]\b', '', 'NDP', 'Recombinasa cromosómica nombrada'),
    ('DIV01', 'DIVERSAS', 'directa', '', r'cell division|chromosome partitioning|\bFtsK\b|\bParA\b', '', 'ND', 'Antes que ESPOR, para que FtsK/SpoIIIE no se asigne a esporulación'),
    # ---- elementos móviles
    ('MOV01', 'MOVIL', 'directa', '', r'transposase|insertion element|\bIS\d{2,4}\b|IstB|DDE domain|Integrase catalytic region|IS481', '', 'ND', 'adapt. MOV01'),
    ('MOV02', 'MOVIL', 'directa', '', r'integrase|resolvase|recombinase', '', 'ND', 'adapt. MOV02 (XerC/XerD excluidas por ADN00)'),
    ('MOV03', 'MOVIL', 'directa', '', r'phage|prophage|terminase|portal protein|capsid|tail tape|tail tube|tail protein|holin|baseplate|head-tail|head morphogenesis|\bgp47\b|Mu protein', '', 'ND', 'adapt. MOV03'),
    ('MOV04', 'MOVIL', 'directa', '', r'conjugal|conjugative|relaxase|mobili[sz]ation|MobA/MobL|\bMobC\b|VirD4|VirB4|type IV secret|TraM recognition|\bTra[DG]\b', '', 'ND', 'adapt. MOV04'),
    ('MOV05', 'MOVIL', 'directa', '', r'reverse transcriptase|group II intron', '', 'ND', 'adapt. MOV05'),
    ('MOV06', 'MOVIL', 'directa', '', r'plasmid (stabili[sz]ation|replication|partition|maintenance)|Replication-relaxation', '', 'ND', 'adapt. MOV06 (solo si el texto dice «plasmid» o Replication-relaxation)'),
    # ---- ADN
    ('NUC00', 'MET_NUC', 'directa', '', r'ribonucleotide', '', 'ND', 'Antes que ADN01: las descripciones de la ribonucleótido reductasa mencionan la síntesis de ADN'),
    ('ADN01', 'ADN', 'directa', '', r'DNA polymerase|\bpolC\b|error-prone|replicative DNA synthesis|DNA helicase|UvrD|\bdnaA\b|primase|topoisomerase|gyrase|DNA repair|mismatch repair', '', 'NDP', 'adapt. INF02'),
    ('ADN02', 'ADN', 'general', '', r'DnaD|damage repair|damage-inducible|SOS response|DNA recombination|^replication protein$|replication initiation|^RePlication protein$', '', 'ND', 'Replicación o reparación sin mecanismo nombrado'),
    # ---- esporulación y motilidad
    ('ESP01', 'ESPOR', 'directa', '', r'sporulation|\bSpo0|\bspo[IV]+[A-Z]*\b|\bSpoV|Stage [0IV]+ sporulation|spore coat|Spore Coat|\bcot[A-Z]\b|germination|gernimation|\bger[A-Z]{1,2}\d?\b|Spore_YhcN|morphogenesis of the spore', '', 'ND', 'adapt. ESP01–ESP03'),
    ('MOT01', 'MOTIL', 'directa', '', r'flagell|\bhag\b|chemotaxis|methyl-accepting|gas vesicle|\bgvp[A-Z]\b', '', 'NDP', 'adapt. MOT01–MOT03'),
    ('MOT02', 'MOTIL', 'general', '', r'motility protein', '', 'ND', 'adapt. MOT04'),
    # ---- señalización (dos componentes) antes que regulación
    ('SEN00', 'SENAL', 'general', '', r'histidine kinase-like', '', 'ND', 'Dominio de tipo cinasa de histidina, sin sistema nombrado'),
    ('SEN01', 'SENAL', 'directa', '', r'response regulator|histidine kinase|His Kinase|two-component (system|sensor|response|regulator)|cheY-homologous receiver|RsbR', '', 'ND', 'adapt. REG01'),
    # ---- regulación transcripcional
    ('REG01', 'REG_TRANS', 'directa', '', r'sigma factor|sigma-54[ -]dependent|Sigma-70 region|\bSinI\b|\bFnr\b|Propionate catabolism activator|Regulator of polyketide synthase|antiterminat', '', 'ND', 'Reguladores con clase o diana nombrada'),
    ('REG02', 'REG_TRANS', 'general', '', r'transcriptional|transcription regulat|transcription factor|regulatory protein|anti-repressor|repressor|activator|helix.turn.helix|\bHTH\b|Cro/C1|\bXRE\b|\btetR\b|LysR|AraC|MarR|MerR|GntR|PadR|ArsR|DeoR|rpiR|LytTr|Winged helix|Negative regulator|effector binding domain|Rha\b|Sigma-54 interaction', '', 'ND', 'adapt. REG02. Familia de reguladores sin diana nombrada'),
    ('SEN02', 'SENAL', 'general', '', r'diguanylate|GGDEF|\bEAL\b|ANTAR|c-di-GMP|\bcAMP\b|cyclic nucleotide|PAS domain|PAS motif|modulator protein', '', 'ND', 'adapt. REG04'),
    # ---- transcripción y traducción
    ('TT01', 'TRANSC_TRAD', 'directa', '', r'ribosom|translation|elongation factor|Elongation factor G|RNA polymerase|GreA|Transcription elongation', '', 'ND', 'adapt. INF01/INF03'),
    ('TT02', 'TRANSC_TRAD', 'general', '', r'\btRNA\b|\bmRNA\b', '', 'ND', 'Unión a RNA sin función nombrada'),
    # ---- estrés, defensa y antagonismo
    ('EST01', 'ESTRES', 'directa', '', r'catalase|superoxide|peroxid|peroxiredoxin|alkyl hydroperoxid|Antioxidant|rubrerythrin|hydrogen peroxide', '', 'ND', 'adapt. EST01 (estrés oxidativo)'),
    ('EST02', 'ESTRES', 'directa', '', r'heat.shock|\bHsp\d+|alpha crystallin|cold.shock|Cold shock|universal stress', '', 'ND', 'adapt. EST02'),
    ('EST03', 'ESTRES', 'general', '', r'^stress protein$', '', 'ND', 'Estrés sin tipo nombrado'),
    ('EST04', 'ESTRES', 'directa', '', r'mechanosensitive|osmotic', '', 'ND', 'adapt. EST06 (osmótico)'),
    ('EST05', 'ESTRES', 'directa', '', r'restriction|CRISPR', '', 'ND', 'adapt. DEF01 (defensa)'),
    ('EST06', 'ESTRES', 'directa', '', r'toxin|bacteriocin|lantibiotic|lantipeptide|cytolysin|\bLXG\b|Rhs element|\bvgr\b|haemolysin|hemolysin', '', 'ND', 'adapt. DEF02/DEF06 (antagonismo)'),
    ('EST07', 'ESTRES', 'directa', '', r'antibiotic|multidrug|drug resistance|tetracycline|glycopeptide|vancomycin|microcin|bacitracin|Fusaric acid resistance|chromate resistance|Cu resistance|CopC|copper resistance|tellurite', '', 'ND', 'adapt. DEF03/EST04 (resistencia)'),
    ('EST08', 'ESTRES', 'general', '', r'immunity protein|\bImm\d+|Lysozyme inhibitor|self-immunity', '', 'ND', 'adapt. DEF04/DEF05 (inmunidad nombrada; los dominios SMI1/KNR4 van a ND05)'),
    ('EST09', 'ESTRES', 'directa', '', r'detoxification', '', 'ND', 'Detoxificación nombrada'),
    # ---- envoltura
    ('ENV01', 'ENVOLT', 'directa', '', r'teichoic|teichuronic|penicillin-binding|N-acetylmuramoyl|Autolysin|LD-carboxypeptidase|ErfK|L,D-transpeptidase|lytic transglycosylase|O-antigen|O-Antigen|oligosaccharide repeat unit|undecaprenyl|GDP-mannose|GDP-L-fucose|GDP-fucose|GDP- ?4|mannose-1-phosphate guanylyltransferase|tyrosine autokinase|Cell wall formation', '', 'ND', 'adapt. PAR01–PAR03'),
    ('ENV02', 'ENVOLT', 'general', '', r'peptidoglycan|cell wall|LysM|LPXTG|CGP-CTERM|sorting domain|flippase|polysaccharide biosynthesis|Polysaccharide deacetylase|capsul', '', 'ND', 'Unión o asociación con la pared sin actividad nombrada'),
    ('PROT00', 'PROT', 'directa', '', r'mannose-protein mannosyltransferase|protein mannosyltransferase', '', 'ND', 'Glicosilación de proteínas, antes que MET_CARB'),
    # ---- transporte
    ('TRC01', 'TR_CARB', 'directa', '', r'\bPTS\b|phosphotransferase system', '', 'ND', 'adapt. TRA01'),
    ('TRC02', 'TR_CARB', 'directa', '', CARBS, T_TRANSP, 'ND', 'Transporte con carbohidrato nombrado'),
    ('TRS01', 'TR_SOLUT', 'directa', '', SOLUTES, T_TRANSP, 'ND', 'Transporte con soluto nombrado'),
    ('TRS02', 'TR_SOLUT', 'general', '', r'\btrkA\b|Kef-type|Zinc Transporter|\bLysE\b|BCCT', '', 'ND', 'Familia de transporte definida por su sustrato'),
    ('TRG01', 'TR_GEN', 'directa', '', r'secretory pathway|secretion system|SecY-interacting|Syd protein|prepilin', '', 'ND', 'Secreción de proteínas'),
    ('TRG02', 'TR_GEN', 'general', '', r'transporter|permease|symporter|antiporter|\bABC\b|ATP-binding cassette|ABC-2|\bMFS\b|Major Facilitator|EamA|\bDMT\b|AbgT|NAAT|exporter|efflux|solute-binding|substrate-binding|binding-protein-dependent|Periplasmic binding protein|NMT1|channel|membrane transport|secretion effector|translocase', '', 'ND', 'adapt. TRA02–TRA06 (sin sustrato)'),
    # ---- metabolismo de compuestos inorgánicos, P y S
    ('INO01', 'MET_INORG', 'directa', '', r'phosphonat|phosphono|\bphn[A-Z]\b|PhnX|PhnW|taurine|TauD|sulfonate|thiosulfate|\bTQO\b|DoxD|sulfite|arsenate|arsenite|carbonate dehydratase|carbonic anhydrase', '', 'NDP', 'adapt. OME02/OME03'),
    ('INO02', 'MET_INORG', 'general', '', r'sulfurtransferase', '', 'ND', ''),
    # ---- cofactores
    ('COF01', 'MET_COF', 'directa', '', r'PdxA|4-hydroxythreonine-4-phosphate|thiamin\w* (biosynth|synth|kinase|pyrophosphokinase)|riboflavin|folate|biotin|cobalamin|NAD synthase|nicotinate|pantothenate|\bheme\b|molybdopterin|menaquinone|ubiquinone|lipoate|\blar[A-E]\b', '', 'NDP', 'adapt. COF01'),
    # ---- nucleótidos
    ('NUC01', 'MET_NUC', 'directa', '', r'ribonucleotide|purine|pyrimidine|nucleoside|cytidine|AIR carboxylase|phosphoribosylaminoimidazole|adenylate kinase|guanylate kinase|thymidyl|\bUMP\b', '', 'ND', 'adapt. NUC01'),
    ('NUC02', 'MET_NUC', 'general', '', r'Ppx/GppA|exopolyphosphatase|Uridine kinase', '', 'ND', 'adapt. NUC01/NUC02 (familia)'),
    # ---- lípidos
    ('LIP01', 'MET_LIP', 'directa', '', r'fatty acid|fatty-acid|acyl-CoA|acyl carrier|Enoyl-\(Acyl|Enoyl-ACP|phospholipid|phospholipase|\blipase\b|glycerophosphodiester|Glycerophosphoryl diester|cardiolipin|sterol', '', 'ND', 'adapt. LIP01'),
    # ---- carbohidratos
    ('AA00', 'MET_AA', 'general', '', r'Ethanolamine utili[sz]ation - propanediol', '', 'ND', 'Nombra etanolamina y propanodiol; MET_CARB queda como secundaria'),
    ('CAR01', 'MET_CARB', 'directa', '', r'glucose|mannose|galact|fructose|xylose|xylonate|arabin|\bribose\b|glucuronate|uronate|inositol|\biol[A-Z]\b|sucrose|maltose|trehalose|lactose|cellobio|chitin|starch|glycogen|amylo|amylase|glucosidase|glucanase|glycosyl hydrolase|glycoside hydrolase|sialidase|neuraminidase|alginate lyase|pyruvate kinase|phosphoenolpyruvate synthase|PEP-utilizing|PEP/pyruvate|propanediol|acetaldehyde dehydrogenase|sugar kinase|Phosphoglycerate mutase|galactonate', '', 'NDP', 'adapt. CAR01/CAR02'),
    ('CAR02', 'MET_CARB', 'general', '', r'Heparinase|polysaccharide lyase', '', 'ND', 'adapt. CAR03'),
    # ---- aminoácidos y compuestos nitrogenados
    ('AA02', 'MET_AA', 'general', '', r'aminotransferase|racemase(s)? family|glutamate synthase|amidotransferase|^amino acid$|ethanolamine utili[sz]ation protein$|Ethanolamine utilisation - propanediol|cyclodeaminase', '', 'ND', 'Clase de enzima o proceso sin sustrato concreto'),
    ('AA01', 'MET_AA', 'directa', '', r'ethanolamine|\beut[A-Z]\b|glutamate|glutamine|aspartate|asparagin|proline|ornithine|arginine|\blysine\b|valine|branched-chain|methionine|homoserine (dehydrogenase|kinase)|diaminopimelate|shikimate|shikimic|chorismate|serine acetyltransferase|\bcysteine|formamid|ectoine|aminohexanoate|fumarylacetoacetate|transaminase', '', 'NDP', 'adapt. AA01/OME04'),
    # ---- energía y transferencia de electrones
    ('ENE01', 'MET_ENER', 'general', '', r'ferredoxin|Redoxin|2Fe-2S|iron-sulfur|BFD-like|flavodoxin|cytochrome|electron transfer|FMN-binding protein|FMN_bind', '', 'ND', 'adapt. OME06 (solo portadores de electrones)'),
    # ---- proteínas
    ('PROT01', 'PROT', 'directa', '', r'\bClp[PX]?\b|chaperone CsaA|neutral protease', '', 'ND', 'Proteasa o chaperona nombrada'),
    ('PROT02', 'PROT', 'general', '', r'peptidase|protease|proteinase|chaperone|chaperonin|protein folding|endopeptidase|metalloprotease|self proteolysis|isoprenylcysteine|Creatinase/Prolidase', '', 'ND', 'adapt. OTR01 (sin sustrato)'),
    # ---- funciones diversas
    ('DIV02', 'DIVERSAS', 'directa', '', r'competence|\bcom[EGK][A-Z]?\b|ComG|DprA|DNA uptake|DNA protecting protein', '', 'NDP', 'adapt. COM01'),
    ('DIV03', 'DIVERSAS', 'general', '', r'\bBMC\b|microcompartment', '', 'ND', 'Microcompartimento sin ruta nombrada'),
    # ---- actividad molecular general
    ('GEN01', 'FUNC_GEN', 'general', '', r'hydrolase|esterase|lipolytic|Abhydrolase|alpha/beta|metallo-hydrolase|Metallo-beta-lactamase|amidohydrolase|\bHAD\b|phosphoesterase|phosphatase|methyltransferase|Methyltransf|acetyltransferase|acyltransferase|Acyltransferase|GNAT|transferase|sulfation|glycosyl|Glycos|oxidoreductase|dehydrogenase|reductase|dehydratase|isomerase|kinase|synthetase|synthase|lyase|deaminase|decarboxylase|isochorismatase|nuclease|helicase|ATPase|\bAAA\b|ATP-binding|DNA-binding|DNA binding|nucleotidyltransferase|TPP enzyme|thiamine pyrophosphate|Pyridoxal-phosphate|pyridoxal phosphate|GHKL|NmrA|cleavage enzyme|epimerase|lactonase|transglutaminase|Transglutaminase|amidase|Phosphotransferase|racemase', '', 'ND', 'adapt. OTR02–OTR05. Actividad general sin proceso'),
]

UNCERTAINTY = r'\b(putative|probable|possible|predicted|homologs? of|related)\b|-like\b|\blike protein\b'
