; Fresh Food Plant Listeria ABM
; v5.1 (28-10-2026): cambios M4 (aerosol/salpicadura restan carga), M5 (crecimiento en suelo),
; M6 (cajones contaminan el tanque de lavado), M7 (umbral de deteccion en el muestreo). Busca "v5.1".
; v5.2 (29-10-2026): limpieza del suelo (siempre con reduccion de limpieza rutinaria, tambien en
; dias de deep-clean) y suelo humedo (mapa water_high) durante toda la jornada h8-21; seca a h22.
; La limpieza (equipo y suelo) se aplica UNA vez por turno, en la ultima hora (como Sullivan), y la
; junta suelo-pared (p-water = 35) recibe eventos random-noise como nicho no limpiable. Las grietas y
; uniones de pilar del suelo (floor_niches.txt) son nichos: no se limpian, siempre humedos, crecen.
; Zona 4 como Fruit_EnABLe_A (cada puerta, 50% equipo / 50% suelo, N_z de Sullivan); trafico por evento
; (reducido h15-16); el lunes usa su propio horario (antes heredaba el del domingo); la limpieza se aplica
; en la ultima hora del bloque de limpieza (admite turnos de 1 o 2 h). El suelo (resina epoxi) tiene su
; propia reduccion por limpieza, 10^-PERT(0, 1.2, 2.4), segun Cai et al. (2020); el suelo del mezzanine
; es de acero y usa la reduccion rutinaria de equipo (all-cln-reduction). Busca "v5.2".
; PLAN DE MUESTREO (02-11-2026, brief v3.1): copia de v5.2 con exportacion de instantaneas del
; universo muestreable (export-states?), episodios por punto (export-episodes?) y perturbaciones
; de robustez (robust-scenario). Con los valores por defecto reproduce v5.2. Busca "MUESTREO".
; Based on: Sullivan et al. (2021), Jung et al. (2022), CPS2019 EnABLe framework
; 1 tick = 1 hour | Simulation: 12 weeks (2016 ticks)
; Areas: dumping-area, clean-room, packaging-area

extensions [csv matrix rnd]

globals [
  ; Time
  operation-schedule current-event
  event day week
  clean-time operation-time
  traffic-level

  ; Transfer tracking
  zone-to-zone avg-listeria-transferred
  introduction-raw sum-raw-load sum-raw-transfer
  floor-introduction maintenance-event
  employee-fcs nfcs-fcs
  condensation-drip           ; contador de gotas de condensacion que alcanzan una zona
  patch-to-patch              ; contador de transferencias parche->parche (traffic + water)
  zone-to-floor-events        ; contador de caidas de producto/Lm desde zona Z1 al suelo o mezzanine

  ; Initial conditions
  ; NOTA: initial-zone-prevalence es ahora un SLIDER de interfaz (global
  ; controlable por BehaviorSpace), no una variable de este bloque, para poder
  ; estudiar el efecto de la siembra inicial (p.ej. 0 estilo Sullivan vs 15).
  initial-plant-prevalence
  final-plant-prevalence

  ; Prevalencia antes y despues de la limpieza profunda del viernes
  friday-prev-before-clean   ; lista de pares [semana prevalencia], tomada antes de cada limpieza profunda del viernes
  friday-prev-after-clean    ; lista de pares [semana prevalencia], tomada despues de cada limpieza profunda del viernes

  ; Biological parameters
  mu-max-rt mu-max-at K af

  ; Cleaning
  all-cln-reduction all-dcln-reduction
  floor-cln-reduction       ; v5.2: fraccion superviviente en suelo tras la limpieza
  prob-cleanable-cln prob-cleanable-dcln
  niche-survival-dry niche-survival-moist niche-survival-wet
  niche-deep-clean-prob niche-deep-clean-survival
  niche-z2-deep-clean-prob niche-z2-deep-clean-survival

  ; Contamination sources
  raw-conc raw-tc flow-rate batch-size raw-prevalence
  floor-conc floor-prevalence
  floor-to-ss-tc floor-to-cb-tc

  ; Rare events
  maintenance-load maintenance-time
  random-load               ; CFU/evento aleatorio (CPS expert elicitation)
  p-random-noise            ; prob. de evento aleatorio (CPS expert elicitation)
  p-zone4-intro             ; prob. de introducción desde zone-4 (CPS expert elicitation)
  zone4-load                ; CFU introducidos por intro desde zone-4 (CPS expert elicitation)
  ; Condensacion
  p-condensation            ; prob. de goteo de condensacion por tick (asumida U(0,2), EnABLe)

  ; Difusion por suelo (patch-spread-traffic / patch-spread-water).
  ; Ref: Chambers IV et al. (2009) "Foodservice sanitation"; Fruit_EnABLe_A.nlogo.
  p-patch-spread            ; prob. base de transferencia entre parches por trafico (PERT 0.03/0.25/0.65)
  p-water-spread            ; prob. base de transferencia entre parches por agua (U(0.01, 0.05))
  spread-tc                 ; coef. de transferencia (% de la carga del parche que se mueve)
  traffic-high              ; nº contactos/h en parches de trafico alto (60)
  traffic-low               ; nº contactos/h en parches de trafico bajo (12)
  traffic-neg               ; nº contactos/h en parches de trafico bajo-residual (0.2)
  p-food-dropped            ; prob. % de caida de producto al suelo desde zona Z1 (U(5,10))
  total-sa

  ; Transfer matrices
  stype-tc-matrix stype-std-matrix
  expert-link-min-matrix expert-link-ml-matrix expert-link-max-matrix
  p-transfer tc

  ; Probabilidades de transferencia (de la matriz 4x4)
  p11 p12 p13 p14
  p21 p22 p23 p24
  p31 p32 p33 p34
  p41 p42 p43 p44

  ; Coeficientes de transferencia (de la matriz 5x5)
  tc11 tc12 tc13 tc14 tc15
  tc21 tc22 tc24 tc25
  tc31 tc34
  tc41 tc42 tc43
  tc51 tc52

  ; Weekly schedule (7 rows = Mon-Sun, 24 columns = hours)
  schedule-day1 schedule-day2 schedule-day3 schedule-day4
  schedule-day5 schedule-day6 schedule-day7

  ; Data collection
  collect-time

  ; Debugging
  debug?

  ; Listas globales de salida (se amplian en cada momento de muestreo)
  all-count-list all-conc-list all-prev-list
  ; Serie semanal ESCALAR de prevalencia TOTAL de planta (un % por snapshot
  ; semanal). Anadida para el analisis de meseta/convergencia del SA de raw-tc.
  total-prev-list
  all-time-contaminated-list all-max-consec-contam-list
  all-time-detect-list all-max-consec-detect-list
  all-contacts-list all-transfers-list all-maintenance-events-list

  ; Area-specific lists
  dumping-all-conc-list dumping-all-count-list
  dumping-all-prev dumping-all-prev-list
  cleanroom-all-conc-list cleanroom-all-count-list
  cleanroom-all-prev cleanroom-all-prev-list
  packaging-all-conc-list packaging-all-count-list
  packaging-all-prev packaging-all-prev-list

  ; Zone-category lists
  z1-all-conc-list z1-all-count-list z1-all-prev z1-all-prev-list
  z2-all-conc-list z2-all-count-list z2-all-prev z2-all-prev-list
  z3-all-conc-list z3-all-count-list z3-all-prev z3-all-prev-list

  ; Prevalencia por tipo de agente (para la validacion)
  belt-prev belt-prev-list belt-count-list
  drain-prev drain-prev-list drain-count-list
  employee-prev employee-prev-list employee-count-list
  tank-prev tank-prev-list tank-count-list

  ; --- Caracterizacion estilo Sullivan et al. 2021 (Table 2) -----------------
  ; Prevalencia por zona en 4 fases de la jornada del dia de muestreo:
  ;   preop (h8, hora previa a produccion), beginning (h9, 1a hora de produccion),
  ;   mid (h12, mitad del bloque de produccion h9-15), end (h15, fin de produccion).
  ; Se promedia sobre la ventana de meseta (ultimas 4 semanas). Cada phase-sum-*
  ; es una lista [all z1 z2 z3] de sumas; phase-days = nº de dias de muestreo sumados.
  phase-days
  phase-sum-pre phase-sum-beg phase-sum-mid phase-sum-end

  ; Intermediate accumulation lists
  concentration-list time-contaminated-list max-consec-contam-list
  time-detect-list max-consec-detect-list

  ; -----------------------------------------------------------
  ; SUBMODELO DE MUESTREO (validacion vs data_real_sampling.xlsx)
  ; -----------------------------------------------------------
  sample-day-num            ; dia de la semana (1=Mon .. 7=Sun) en que se muestrea
  sample-event-count        ; nº de eventos de muestreo realizados en la simulacion
  ; Acumuladores por (z-category × cleaning-state)
  ;   key: "<z-category>-<0|1>" -> 0=pre-clean, 1=post-clean
  sample-n-z1-pre  sample-n-z2-pre  sample-n-z3-pre
  sample-n-z1-post sample-n-z2-post sample-n-z3-post
  sample-pos-z1-pre  sample-pos-z2-pre  sample-pos-z3-pre
  sample-pos-z1-post sample-pos-z2-post sample-pos-z3-post
  ; Acumuladores por area (z-location)
  sample-n-dump  sample-n-clean  sample-n-pack
  sample-pos-dump sample-pos-clean sample-pos-pack
  ; Buffer CSV: lista de listas con los registros generados
  ;   [event-number cleaning-state who z-category z-location lm-detect]
  sample-records
  ; Plan fijo de muestreo real:
  ;   [cleaning-state sampling-point-number sampling-point agent-who agent-name]
  real-sampling-plan

  ; -----------------------------------------------------------
  ; VALIDACION ESTILO SULLIVAN et al. (2021)
  ; -----------------------------------------------------------
  ; Capa de muestreo in silico que hisopa los AGENTES mapeados del plan
  ; enriquecido (validation_sampling_plan.txt) en su estado de limpieza,
  ; agrupando por ZONA REAL (no por la z-category del agente), con
  ; numerador/denominador identicos a los datos reales (positivos/sitios)
  ; dentro de cada celda zona_real x estado-limpieza. La prevalencia se
  ; agrega (pooled) en la ventana post-burn-in (week > val-burnin-weeks).
  validation-sampling?      ; true si el plan enriquecido existe y se cargo
  val-plan                  ; lista de [sampling_number cleaning_state real_zone who point-no name]
  val-burnin-weeks          ; semanas de burn-in descartadas (medicion en week >)
  ; Acumuladores pooled por celda zona_real (1/2/3) x limpieza (0=pre,1=post)
  val-n-z1-pre  val-n-z2-pre  val-n-z3-pre
  val-n-z1-post val-n-z2-post val-n-z3-post
  val-pos-z1-pre  val-pos-z2-pre  val-pos-z3-pre
  val-pos-z1-post val-pos-z2-post val-pos-z3-post
  ; Muestreo de PARCHES DE SUELO (p-listeria) estilo Sullivan et al. 2021: en los
  ; sitios de tipo drenaje/suelo del plan se hisopa ademas la capa de suelo del
  ; parche bajo el agente. Acumuladores paralelos por celda zona_real x limpieza.
  val-fl-n-z1-pre  val-fl-n-z2-pre  val-fl-n-z3-pre
  val-fl-n-z1-post val-fl-n-z2-post val-fl-n-z3-post
  val-fl-pos-z1-pre  val-fl-pos-z2-pre  val-fl-pos-z3-pre
  val-fl-pos-z1-post val-fl-pos-z2-post val-fl-pos-z3-post
  ; Muestreo por CATEGORIA de equipo (z-item-name, col 8 de agents_smartlist),
  ; para la validacion por categoria estilo Sullivan. Listas paralelas:
  ;   val-cat-names = categorias distintas (ordenadas), val-cat-n / val-cat-pos = contadores.
  val-cat-names val-cat-n val-cat-pos
  ; Plan de muestreo de PARCHES DE SUELO por coordenada (validation_floor_plan.txt):
  ;   lista de [sampling_number cleaning_state real_zone pxcor pycor name]
  val-floor-plan val-floor-sampling?
  ; --- Acumuladores POR CAMPANA (3 muestreos reales; index camp-1 = 0..2) ---
  ; Reproducen el diseno real: M1 pre+post, M2 pre+post(7pt), M3 pre+post(7pt),
  ; disparados en 3 semanas distintas de la meseta (active-campaign).
  ;   val-cat-camp-*  = lista de 3 sublistas paralelas a val-cat-names (categoria).
  ;   val-camp-cell-* = lista de 3 sublistas de 6 celdas zona_real(1/2/3) x limpieza(0/1);
  ;                     index de celda = (zcat - 1) + (cstate * 3).
  ;   val-flcamp-cell-* = idem para el muestreo de PARCHES DE SUELO.
  val-cat-camp-n val-cat-camp-pos
  val-camp-cell-n val-camp-cell-pos
  val-flcamp-cell-n val-flcamp-cell-pos
  ; Registros por (semana x sitio) para la curva prevalencia-vs-semana (burn-in)
  ;   [week real_zone cleaning_state who result]
  val-weekly-records

  ; MUESTREO: exportacion (no consume numeros aleatorios)
  exp-points                ; [ kind ref static-csv area ] por punto de U, en orden fijo
  exp-cont                  ; estado contaminado (0/1) de cada punto en el tick anterior
  ep-start                  ; tick de inicio del episodio abierto de cada punto (-1 = ninguno)
  ep-c0                     ; [rutinarias profundas] aplicadas antes del inicio del episodio
  c-prev                    ; [rutinarias profundas] aplicadas antes del tick anterior
  states-buffer episodes-buffer
  n-deep-cleans n-routine-cleans
]

breed [zones a-zone]
breed [listeria a-listeria]

directed-link-breed   [contact-links   contact-link]
undirected-link-breed [proximity-links proximity-link]

zones-own [
  z-category            ; 1=food-contact, 2=non-food-contact, 3=environmental
  z-item-name           ; tank, belt, drain, employee, etc.
  z-height              ; cm desde el suelo
  z-area                ; surface area (cm2)
  z-cleanable?          ; true/false
  z-location            ; dumping-area | clean-room | packaging-area
  z-material-category   ; 1=SS, 2=plastic, 3=cardboard, 4=hand, 5=gloves
  z-water               ; 1=dry, 2=moist, 3=visible water, 4=post-clean (transient)
  z-default-water       ; baseline water level
  z-listeria            ; CFU count
  z-listeria-concentration  ; CFU/cm2
  z-prev                ; above detection threshold? (0/1)
  z-time-contaminated   ; horas acumuladas con Listeria presente
  z-max-consec-contam   ; max consecutive hours contaminated
  z-time-detect         ; cumulative hours above detection threshold
  z-max-consec-detect   ; max consecutive hours above threshold
  z-contam-counter      ; contador de horas consecutivas contaminado
  z-prev-counter        ; contador de horas consecutivas detectable
  z-contacts            ; total contamination contacts received
  z-transfers           ; total contamination transfers made
  z-food                ; eventos procedentes de la materia prima
  z-maintenance         ; eventos procedentes del mantenimiento
  z-niches-established  ; times uncleanable site first contaminated
  ; --- Clustering de agentes estilo Sullivan et al. 2021 (HCPC) ---
  z-zone4               ; nº de veces contaminado desde objetos de zone-4
  z-random              ; nº de veces contaminado desde evento aleatorio
  z-conc-sum            ; suma de concentracion sobre ticks contaminados (para conc media)
  z-out-links
  z-in-links
  z-undirected-links
  z-sampled?            ; ya muestreada en el evento de muestreo actual?
  z-resample?           ; marcada para re-muestreo posterior (placeholder EnABLe)
]

patches-own [
  p-water
  p-listeria
  p-listeria-concentration
  p-traffic
  p-area
  ; Ceiling condensation
  c-listeria                  ; CFU en la superficie del techo sobre este parche
  c-listeria-concentration    ; CFU/cm2 en el techo
  c-water                     ; nivel de agua en techo (1=seco, 2=humedo, 3=agua visible)
  ; Mezzanine floor (solo parches bajo los mezzanines IDs 91/92)
  m-floor-listeria            ; CFU en el suelo del mezzanine sobre este parche
  m-floor-listeria-concentration  ; CFU/cm2 en el suelo del mezzanine
  m-water                     ; nivel de agua en suelo de mezzanine
  m-height                    ; altura del mezzanine en cm (0 si no hay mezzanine)
  p-niche?                    ; v5.2: grieta / union de pilar del suelo (nicho no limpiable)
]

; ===========================================================
;  SETUP
; ===========================================================

to setup
  clear-all
  file-close-all
  set debug? true
  random-seed local-seed
  with-local-randomness [
    random-seed local-seed
    import-network
    ask zones [ zones-setup ]
    setup-environment
    import-floor-niches   ; v5.2
    import-matrices
    setup-submodel-params
    apply-robust-scenario   ; MUESTREO: tras el sorteo, sin consumir RNG
    ask links [ set color black set thickness 0.2 ]
    seed-initial-contamination
    setup-weekly-schedule
    ; random-noise se dispara por Bernoulli en cada tick de `go` (identico
    ; a EnABLe). No se necesita precomputar la lista de Poisson.
  ]
  set initial-plant-prevalence (
    (count zones with [z-listeria-concentration > 0.1  and z-area <= 100] +
     count zones with [z-listeria-concentration > 0.016 and z-area > 100]) /
    max (list 1 count zones) * 100
  )
  set final-plant-prevalence 0

  ; Inicializa todas las listas de salida
  set all-count-list []            set all-conc-list []
  set total-prev-list []
  set all-prev-list []             set all-time-contaminated-list []
  set all-max-consec-contam-list []  set all-time-detect-list []
  set all-max-consec-detect-list [] set all-contacts-list []
  set all-transfers-list []        set all-maintenance-events-list []

  set dumping-all-conc-list []   set dumping-all-count-list []   set dumping-all-prev-list []
  set cleanroom-all-conc-list [] set cleanroom-all-count-list [] set cleanroom-all-prev-list []
  set packaging-all-conc-list [] set packaging-all-count-list [] set packaging-all-prev-list []

  set z1-all-conc-list [] set z1-all-count-list [] set z1-all-prev-list []
  set z2-all-conc-list [] set z2-all-count-list [] set z2-all-prev-list []
  set z3-all-conc-list [] set z3-all-count-list [] set z3-all-prev-list []

  set belt-prev-list []     set belt-count-list []
  set drain-prev-list []    set drain-count-list []
  set employee-prev-list [] set employee-count-list []
  set tank-prev-list []     set tank-count-list []

  ; Caracterizacion Sullivan: acumuladores de prevalencia por zona x fase
  set phase-days 0
  set phase-sum-pre [0 0 0 0]  set phase-sum-beg [0 0 0 0]
  set phase-sum-mid [0 0 0 0]  set phase-sum-end [0 0 0 0]

  set friday-prev-before-clean []
  set friday-prev-after-clean  []

  setup-export   ; MUESTREO
  ask zones [ zone-recolor ]
  setup-diagnostics
  reset-ticks
end

; ===========================================================
;  DEBUGGING
; ===========================================================

to setup-diagnostics
  if debug? [
    output-print "===== SETUP DIAGNOSTICS ====="
    output-print (word "zones: " count zones)
    output-print (word "turtles: " count turtles)
    output-print (word "listeria turtles: " count listeria)
    output-print (word "contact-links: " count contact-links)
    output-print (word "proximity-links: " count proximity-links)
    output-print (word "contaminated zones: " (count zones with [ z-listeria > 0 ]))
    output-print (word "total listeria in zones: " (sum [ z-listeria ] of zones))
    if any? zones [
      output-print (word "z-category values: " (sort (remove-duplicates [ z-category ] of zones)))
      output-print (word "material values: " (sort (remove-duplicates [ z-material-category ] of zones)))
      output-print (word "zone x range: " (min [ xcor ] of zones) " to " (max [ xcor ] of zones))
      output-print (word "zone y range: " (min [ ycor ] of zones) " to " (max [ ycor ] of zones))
      output-print (word "world x range: " min-pxcor " to " max-pxcor)
      output-print (word "world y range: " min-pycor " to " max-pycor)
    ]
    output-print "============================="
  ]
end

; ===========================================================
;  NETWORK IMPORT
; ===========================================================

to import-network
  set-default-shape turtles "circle"
  import-attributes
  import-real-sampling-plan
  import-validation-plan
  import-directed-links
  import-undirected-links
  reset-ticks
end

to import-attributes
  file-close-all
  file-open "agents_smartlist.txt"

  while [ not file-at-end? ] [
    let line file-read-line
    if trim line != "" [
      let items split line "	"

      ;; Formato del fichero:
      ;; [type] [x] [y] [z-category] [height] [area] [cleanable] [name] [location] [function] [material]
      ifelse length items >= 12 [
        carefully [
          create-zones 1 [
            set xcor                 read-from-string item 1 items
            set ycor                 read-from-string item 2 items
            set z-category           read-from-string item 3 items
            set z-height             read-from-string item 4 items
            set z-area               read-from-string item 5 items
            set z-cleanable?         (read-from-string item 6 items) = 1
            set z-item-name          trim item 7 items
            set z-location           trim item 8 items
            set z-material-category  material-to-num (trim item 10 items)
            set z-default-water  read-from-string item 11 items   ; ajusta el índice si es distinto
            set z-water              z-default-water
          ]
        ] [
          output-print (word "ERROR import-attributes: " error-message " | line: " line)
        ]
      ] [
        if debug? [ output-print (word "SKIPPED malformed agent line: " line) ]
      ]
    ]
  ]

  file-close
end

to import-real-sampling-plan
  set real-sampling-plan []
  if not file-exists? "real_sampling_plan.txt" [
    output-print "WARNING: real_sampling_plan.txt not found; sampling will use random fallback."
    stop
  ]

  file-open "real_sampling_plan.txt"
  if not file-at-end? [ let header file-read-line ]
  while [ not file-at-end? ] [
    let line file-read-line
    if trim line != "" [
      let items split line "	"
      ifelse length items >= 5 [
        carefully [
          set real-sampling-plan lput
            (list
              read-from-string item 0 items
              read-from-string item 1 items
              trim item 2 items
              read-from-string item 3 items
              trim item 4 items)
            real-sampling-plan
        ] [
          output-print (word "ERROR import-real-sampling-plan: " error-message " | line: " line)
        ]
      ] [
        if debug? [ output-print (word "SKIPPED malformed sampling-plan line: " line) ]
      ]
    ]
  ]
  file-close
end

; -----------------------------------------------------------
; Carga del plan de validacion enriquecido (con ZONA REAL).
; Formato (tab): cleaning_state  real_zone  agent_who  sampling_point_number  agent_name
; Activa validation-sampling? si se carga al menos una fila.
; -----------------------------------------------------------
to import-validation-plan
  set val-plan []
  set validation-sampling? false
  ; Ventana de medicion = ultimas 4 semanas del horizonte (region de meseta;
  ; el diagnostico de burn-in mostro que la prevalencia sigue subiendo hasta
  ; ~sem 10-12 en esta planta refrigerada, por lo que medir en sem 2-4
  ; subestima). Con time-of-simulation=12 -> burn-in 8 -> mide sem 9-12.
  set val-burnin-weeks max (list 1 (time-of-simulation - 4))
  set val-weekly-records []
  set val-n-z1-pre 0   set val-n-z2-pre 0   set val-n-z3-pre 0
  set val-n-z1-post 0  set val-n-z2-post 0  set val-n-z3-post 0
  set val-pos-z1-pre 0  set val-pos-z2-pre 0  set val-pos-z3-pre 0
  set val-pos-z1-post 0 set val-pos-z2-post 0 set val-pos-z3-post 0
  set val-fl-n-z1-pre 0   set val-fl-n-z2-pre 0   set val-fl-n-z3-pre 0
  set val-fl-n-z1-post 0  set val-fl-n-z2-post 0  set val-fl-n-z3-post 0
  set val-fl-pos-z1-pre 0  set val-fl-pos-z2-pre 0  set val-fl-pos-z3-pre 0
  set val-fl-pos-z1-post 0 set val-fl-pos-z2-post 0 set val-fl-pos-z3-post 0
  ; Vocabulario de categorias (z-item-name) y contadores por categoria
  set val-cat-names sort remove-duplicates [ z-item-name ] of zones
  set val-cat-n   n-values (length val-cat-names) [ 0 ]
  set val-cat-pos n-values (length val-cat-names) [ 0 ]
  ; Acumuladores por campana (3 muestreos): sublistas inicializadas a cero.
  let ncat length val-cat-names
  set val-cat-camp-n      (list (n-values ncat [0]) (n-values ncat [0]) (n-values ncat [0]))
  set val-cat-camp-pos    (list (n-values ncat [0]) (n-values ncat [0]) (n-values ncat [0]))
  set val-camp-cell-n     (list (n-values 6 [0]) (n-values 6 [0]) (n-values 6 [0]))
  set val-camp-cell-pos   (list (n-values 6 [0]) (n-values 6 [0]) (n-values 6 [0]))
  set val-flcamp-cell-n   (list (n-values 6 [0]) (n-values 6 [0]) (n-values 6 [0]))
  set val-flcamp-cell-pos (list (n-values 6 [0]) (n-values 6 [0]) (n-values 6 [0]))

  if not file-exists? "validation_sampling_plan.txt" [
    output-print "WARNING: validation_sampling_plan.txt not found; Sullivan-style validation disabled."
    stop
  ]
  file-open "validation_sampling_plan.txt"
  if not file-at-end? [ let header file-read-line ]
  while [ not file-at-end? ] [
    let line file-read-line
    if trim line != "" [
      let items split line "	"
      ifelse length items >= 4 [
        carefully [
          set val-plan lput
            (list
              read-from-string item 0 items   ; sampling_number (campana 1/2/3)
              read-from-string item 1 items   ; cleaning_state
              read-from-string item 2 items   ; real_zone
              read-from-string item 3 items   ; agent_who
              ifelse-value (length items >= 5) [ read-from-string item 4 items ] [ 0 ]  ; point-no
              ifelse-value (length items >= 6) [ trim item 5 items ] [ "" ])             ; name
            val-plan
        ] [
          output-print (word "ERROR import-validation-plan: " error-message " | line: " line)
        ]
      ] [
        if debug? [ output-print (word "SKIPPED malformed validation-plan line: " line) ]
      ]
    ]
  ]
  file-close
  set validation-sampling? (length val-plan > 0)
  if debug? [ output-print (word "validation plan rows: " length val-plan " | validation-sampling? " validation-sampling?) ]
  import-validation-floor-plan
end

; Carga validation_floor_plan.txt -> val-floor-plan = lista de
;   [sampling_number cleaning_state real_zone pxcor pycor name]  (parches de suelo por coordenada).
to import-validation-floor-plan
  set val-floor-plan []
  set val-floor-sampling? false
  if not file-exists? "validation_floor_plan.txt" [
    if debug? [ output-print "validation_floor_plan.txt no encontrado; muestreo de suelo por coordenada desactivado." ]
    stop
  ]
  file-open "validation_floor_plan.txt"
  if not file-at-end? [ let header file-read-line ]
  while [ not file-at-end? ] [
    let line file-read-line
    if trim line != "" [
      let items split line "\t"
      if length items >= 5 [
        carefully [
          set val-floor-plan lput
            (list
              read-from-string item 0 items   ; sampling_number (campana 1/2/3)
              read-from-string item 1 items   ; cleaning_state
              read-from-string item 2 items   ; real_zone
              read-from-string item 3 items   ; pxcor
              read-from-string item 4 items   ; pycor
              ifelse-value (length items >= 6) [ trim item 5 items ] [ "" ])  ; name
            val-floor-plan
        ] [ output-print (word "ERROR import-validation-floor-plan: " error-message " | line: " line) ]
      ]
    ]
  ]
  file-close
  set val-floor-sampling? (length val-floor-plan > 0)
  if debug? [ output-print (word "floor plan rows: " length val-floor-plan " | val-floor-sampling? " val-floor-sampling?) ]
end

to-report material-to-num [ mat ]
  if mat = "stainless" [ report 1 ]
  if mat = "plastic"   [ report 2 ]
  if mat = "cardboard" [ report 3 ]
  if mat = "hand"      [ report 4 ]
  if mat = "gloves"    [ report 5 ]
  report 2
end

to-report default-water-for [ iname loc ]
  if iname = "drain" or iname = "drain-long" or iname = "drain-long-in" [ report 3 ]
  if iname = "employee" [ report 1 ]
  if loc = "dumping-area"   [ report 3 ]
  if loc = "clean-room"     [ report 2 ]
  if loc = "packaging-area" [ report 2 ]
  report 1
end

to import-directed-links
  file-close-all
  file-open "dlinks.txt"

  while [ not file-at-end? ] [
    let line file-read-line
    if trim line != "" [
      carefully [
        ;; Formato del fichero: un par por linea, separado por espacios: "src dst".
        ;; Los ID del fichero empiezan en 1; los who de las tortugas empiezan en 0 tras clear-all/create-zones.
        let pair read-from-string (word "[" line "]")
        if length pair >= 2 [
          let src (item 0 pair) - 1
          let dst (item 1 pair) - 1
          let src-node one-of zones with [ who = src ]
          let dst-node one-of zones with [ who = dst ]

          if src-node != nobody and dst-node != nobody and src-node != dst-node [
            ask src-node [
              if not contact-link-neighbor? dst-node [
                create-contact-link-to dst-node
              ]
            ]
          ]
        ]
      ] [
        output-print (word "ERROR import-directed-links: " error-message " | line: " line)
      ]
    ]
  ]

  file-close
end

to import-undirected-links
  file-close-all
  file-open "links.txt"

  while [ not file-at-end? ] [
    let line file-read-line
    if trim line != "" [
      carefully [
        ;; Formato del fichero: un par por linea, separado por espacios: "nodeA nodeB".
        let pair read-from-string (word "[" line "]")
        if length pair >= 2 [
          let a (item 0 pair) - 1
          let b (item 1 pair) - 1
          let node-a one-of zones with [ who = a ]
          let node-b one-of zones with [ who = b ]

          if node-a != nobody and node-b != nobody and node-a != node-b [
            if not [ proximity-link-neighbor? node-b ] of node-a [
              ask node-a [
                create-proximity-link-with node-b
              ]
            ]
          ]
        ]
      ] [
        output-print (word "ERROR import-undirected-links: " error-message " | line: " line)
      ]
    ]
  ]

  file-close
end

; ===========================================================
;  MATRICES
; ===========================================================

to import-matrices
  let em (csv:from-file "expert-transfer-min-matrix_produce.csv")
  set expert-link-min-matrix matrix:from-row-list em
  let eml (csv:from-file "expert-transfer-ml-matrix_produce.csv")
  set expert-link-ml-matrix matrix:from-row-list eml
  let emx (csv:from-file "expert-transfer-max-matrix_produce.csv")
  set expert-link-max-matrix matrix:from-row-list emx
  let stc (csv:from-file "transfer-tc-matrix-stype.csv")
  set stype-tc-matrix matrix:from-row-list stc
  let ssd (csv:from-file "transfer-std-matrix-stype.csv")
  set stype-std-matrix matrix:from-row-list ssd
end

; ===========================================================
;  PARAMETERS
; ===========================================================

to setup-submodel-params
  set af 1

  ; -----------------------------------------------------------
  ; CINETICA DE CRECIMIENTO
  ; -----------------------------------------------------------
  ; Tiempo de generacion (GT) de L. monocytogenes en mezcla de fruta
  ; refrigerada (4-8 C): U(47, 155) h.
  ; Ref: Ziegler M., Ruegg S., Stephan R., Guldimann C. (2018).
  ;      "Growth potential of Listeria monocytogenes in twelve different
  ;       types of RTE salads". Italian Journal of Food Safety, 7(1):7581.
  ;      https://doi.org/10.4081/ijfs.2018.7581
  ; Tasa: mu = ln(2) / GT  ->  rango aproximado 0.0045 - 0.0147 h^-1
  let GT randomfloat-in-range 47 155
  set mu-max-rt ((ln 2) / GT)

  ; PLANTA REFRIGERADA: dumping-area, clean-room y packaging-area
  ; mantienen temperatura 4-8 C, por lo que las tres salas usan la
  ; misma tasa de crecimiento. mu-max-at se iguala a mu-max-rt para
  ; no aplicar tasa "ambiente" en ninguna sala.
  set mu-max-at mu-max-rt

  ; Capacidad de carga (K) en superficies de planta a <5 C.
  ; Ref: FDA/FSIS (2003). "Quantitative Assessment of the Relative Risk
  ;      to Public Health from Foodborne Listeria monocytogenes Among
  ;      Selected Categories of RTE Foods". Center for Food Safety and
  ;      Applied Nutrition.
  ; Valor base 1e5 CFU; alternativa: U(1e4, 1e6) para incertidumbre.
  set K 10 ^ 5

  ; -----------------------------------------------------------
  ; LIMPIEZA Y SANITIZACION (reduccion logaritmica)
  ; -----------------------------------------------------------
  ; Limpieza rutinaria: PERT(-8, -6, -1.5, lambda=4) log10 reduccion.
  ; Identico al deep-clean y al valor usado en Fruit_EnABLe (Sullivan et al. 2021)
  ; y en EnABLe (Zoellner et al. 2019). Fuente: FDA/FSIS (2013); Mokhtari et al. (2018).
  set all-cln-reduction  (10 ^ (random-pert -8 -6 -1.5 4))

  ; v5.2: limpieza del SUELO (recubierto de resina epoxi). Reduccion log10 ~ PERT(0, 1.2, 2.4):
  ; Cai et al. (2020, Appl Environ Microbiol 87:e01748-20), cupones de cemento con epoxi con
  ; L. monocytogenes adherida 48 h: ~0 log con el tratamiento menos intenso (0.6 ml/l NaOCl,
  ; 0.015 Pa, 30 s) y ~2.4 log con el mas intenso (2.4 ml/l, 5 Pa, 5 min). Moda en el punto
  ; medio del rango ensayado (supuesto: protocolo real de la planta no cuantificado).
  set floor-cln-reduction (10 ^ (random-pert -2.4 -1.2 0 4))

  ; Deep-clean (saneamiento completo con sanitizante): PERT(-8, -6, -1.5, 4).
  ; Refs:
  ;   - FDA/FSIS (2013). Interagency Risk Assessment: Listeria
  ;     monocytogenes in RTE Foods - Refrigerated or Frozen Ready-to-Eat
  ;     Foods.
  ;   - Zoellner et al. (2019), citado arriba.
  ;   - Mokhtari et al. (2018), citado arriba (escenarios 1-4 log10).
  set all-dcln-reduction (10 ^ (random-pert -8 -6 -1.5 4))

  ; Probabilidad de que un sitio "limpiable" sea efectivamente limpiado.
  ; Ref: Zoellner C., Wiedmann M., Ivanek R. (2018). "An assessment of
  ;      listeriosis risk associated with a contaminated production lot
  ;      of frozen vegetables consumed under alternative consumer handling
  ;      scenarios". J. Food Prot., 82(12): 2174-2193.
  ;      (asumido U(95, 100) en CPS EnABLe A/B).
  set prob-cleanable-cln  (random-in-range 95 100)
  set prob-cleanable-dcln (random-in-range 95 100)

  ; Supervivencia de Lm en nichos (sitios no limpiables) por humedad.
  ; Refs:
  ;   - Stessl B., Rueckerl I., Wagner M. (2014). "Multilocus sequence
  ;     typing (MLST) of Listeria monocytogenes". En: Methods Mol. Biol.
  ;     1157:73-83 (datos de persistencia en planta).
  ;   - Carpentier B., Cerf O. (2011). "Review - Persistence of Listeria
  ;     monocytogenes in food industry equipment and premises". Int. J.
  ;     Food Microbiol., 145(1):1-8.
  ; PERSISTENCIA DE NICHOS (recalibracion objetivo Z3: 45% pre / 22% post).
  ; Modelo de anidamiento tipo EnABLe: un sitio no-limpiable colonizado se
  ; comporta como reservorio permanente -> NO decae pasivamente y se
  ; mantiene humedo (ver dry-water) para crecer hasta saturar a K.
  ; Por eso el decaimiento pasivo se DESACTIVA (survival = 1.0). Estas
  ; variables se conservan como palanca de calibracion: subirlas por debajo
  ; de 1.0 reintroduce una perdida lenta si el reservorio sobre-predice.
  set niche-survival-dry   1.0
  set niche-survival-moist 1.0
  set niche-survival-wet   1.0

  ; Deep-clean sobre nichos: DESACTIVADO por defecto (prob=0) -> nichos =
  ; reservorio permanente puro (modelo EnABLe). Asi el Z3 post-clean queda
  ; determinado por la fraccion de sitios no-limpiables colonizados, que es
  ; la cantidad a medir y calibrar primero (objetivo Z3 post ~= 22%).
  ;
  ; PALANCA DE AJUSTE: si Z3 post sobre-predice (p.ej. ~42% con los 19
  ; sitios no-limpiables actuales), subir niche-deep-clean-prob para que el
  ; deep-clean elimine parte del reservorio. OJO: survival debe llevar la
  ; concentracion por debajo del umbral de deteccion (~0.016 CFU/cm2) sin
  ; aniquilar la poblacion (z-listeria > 1), lo cual depende del area del
  ; sitio. Alternativa preferible: reducir el nº de sitios Z3 no-limpiables
  ; en agents_smartlist.txt hasta que la fraccion colonizada ~= 22%.
  set niche-deep-clean-prob 0
  set niche-deep-clean-survival 1e-3

  ; HARBORAGE Z2 (gomas, juntas, ruedas: objetivo Z2 post ~= 6.7%).
  ; Los sitios Z2 no-limpiables se modelan como nichos (humedos, sin decay,
  ; crecen a K) con su propia palanca de deep-clean, separada de Z3.
  ;
  ; CALIBRACION (medida con 5 seeds): la colonizacion de los Z2 no-limpiables
  ; es marginal (~1-5 sitios; los wheels-belt apenas reciben contaminacion
  ; por spread, solo via sembrado inicial). Por eso el factor limitante es la
  ; COLONIZACION, no la persistencia: con prob=0 (harborage pleno, como Z3)
  ; Z2 post ~= 6.4%, que clava el objetivo. Subir la prob (matar mas) lleva
  ; Z2 post a 0 porque elimina los pocos sitios colonizados.
  ; -> Valor calibrado = 0. El knob queda disponible para REDUCIR Z2 si la
  ;    validacion de 30 seeds mostrara sobre-prediccion.
  set niche-z2-deep-clean-prob 0
  set niche-z2-deep-clean-survival 1e-7

  ; -----------------------------------------------------------
  ; INTRODUCCION DESDE MATERIA PRIMA (cajones / lotes)
  ; -----------------------------------------------------------
  ; Concentracion de Lm en producto crudo (CFU/g): Gamma(alpha, theta).
  ; Parametrizacion Fruit_EnABLe (Sullivan et al. 2021): media=0.1 CFU/g, var=5.2.
  ; alpha = mean^2/var = 0.01/5.2; theta = mean/var = 0.1/5.2.
  let fruit-conc-mean 0.1
  let fruit-conc-var  5.2
  let fruit-conc-alpha (fruit-conc-mean ^ 2) / fruit-conc-var
  let fruit-conc-theta fruit-conc-mean / fruit-conc-var
  set raw-conc (random-gamma fruit-conc-alpha fruit-conc-theta)

  ; Coeficiente de transferencia producto->superficie (PROXY: carne->acero inox).
  ; Ref: Hoelzer K., Pouillot R., Gallagher D., Silverman M.B., Kause J.,
  ;      Dennis S. (2012). "Estimation of Listeria monocytogenes transfer
  ;      coefficients and efficiency of bacterial removal through cleaning
  ;      and sanitation". Int. J. Food Microbiol., 157(2): 267-277.
  ;
  ; LIMITACION (declarada explicitamente): NO existe un coeficiente de
  ; transferencia validado especificamente para la fruta procesada -> acero inoxidable
  ; bajo las condiciones de esta planta. Hoelzer et al. (2012) NO es un estudio
  ; de esta fruta; sus medias log10 cubren multiples combinaciones de superficies
  ; (alimento<->guante/acero/tabla) y eficiencias de sanitizacion. El valor
  ; basal mu-tc = -0.28 se usa como PROXY central; la incertidumbre sobre esa
  ; media log10 se evalua en el analisis de sensibilidad (escenarios -0.45,
  ; -0.28, -0.10) variando el slider `mu-tc` desde BehaviorSpace.
  ;
  ; Distribucion: 10 ^ Normal(mu-tc, sd-tc), truncada (clamp) a [0, 1].
  ; mu-tc y sd-tc son SLIDERS de interfaz (globals controlables por
  ; BehaviorSpace). setup-submodel-params NO los sobrescribe: solo lee su valor.
  ; raw-tc se sortea UNA VEZ por iteracion/corrida (aqui, en setup) y se aplica
  ; por lote contaminado en raw-material-introduction via random-binomial.
  set raw-tc min (list 1 (10 ^ random-normal (-0.28) (0.2)))

  ; Caudal y tamano de cajon (parametros especificos de la planta).
  ; Valores facilitados por la jefa de planta (comunicacion personal):
  ;   - flow-rate  = 30 cajones/h
  ;   - batch-size = 13000 g/cajon
  ; Sustituyen a los valores por defecto de Sullivan et al. (2021)
  ; (4.4 cajones/h, 453592 g/cajon) por ser datos reales de la planta.
  set flow-rate  30
  set batch-size 13000

  ; Prevalencia de entrada de Lm en materia prima (Rd) por dia.
  ; -----------------------------------------------------------
  ; Prevalencia de L. monocytogenes en la fruta entera que entra en la planta.
  ; Fan et al. (2023): 0.9% positive whole fruit, n = 110.
  ; Min y max representan el intervalo binomial exacto (Clopper-Pearson)
  ; aproximado al 95% para esa prevalencia observada.
  ;
  ; Distribucion beta-PERT en escala log10:
  ;   min  = -3.638  ; log10(0.00023) ~ 0.023%
  ;   mode = -2.046  ; log10(0.009)   ~ 0.9%   (valor mas probable)
  ;   max  = -1.304  ; log10(0.0496)  ~ 4.96%
  ; lambda = 5.4 (igual que Sullivan et al. 2021 para Rd). NOTA: la
  ; implementacion local de random-pert solo es una beta-PERT estandar para
  ; lambda = 4 (ver comentario en `to-report random-pert`); con lambda = 5.4
  ; la forma se aproxima pero no es exactamente PERT clasico.
  let prev-min -3.638    ; log10(0.00023)
  let prev-ml  -2.046    ; log10(0.009), valor mas probable ~ 0.9%
  let prev-max -1.304    ; log10(0.0496)
  set raw-prevalence (10 ^ (random-pert prev-min prev-ml prev-max 5.4))

  ; -----------------------------------------------------------
  ; INTRODUCCION DESDE EL SUELO (cross-contamination del suelo a equipo)
  ; -----------------------------------------------------------
  ; Concentracion de Lm en suelo: log10 ~ Normal(4.2, 2.2) CFU/cm2,
  ; truncado a [1, 7.4]. Ref: conjunto de datos de Sullivan G., Wiedmann M. (2020)
  ; agregado en Sullivan et al. (2021), "Modeling environmental Lm
  ; contamination". Compr. Rev. Food Sci. Food Saf., 20(1): 581-602.
  ; v4 fix: el truncado [1, 7.4] se aplica al EXPONENTE (log10) en la propia
  ; linea. Las antiguas comprobaciones `if floor-conc > 7.4` clampaban el
  ; VALOR de concentracion a 7.4 (bug: floor-conc quedaba constante = 7.4).
  set floor-conc (10 ^ min (list 7.4 (max (list 1 (random-normal 4.2 2.2)))))
  set floor-prevalence (0.079 * af)

  ; -----------------------------------------------------------
  ; EVENTOS RAROS (mantenimiento, ruido aleatorio, zone-4)
  ; -----------------------------------------------------------
  ; Carga de Lm introducida en eventos de mantenimiento.
  ; Ref: CPS 2019 expert elicitation; distribucion 10^PERT(0, 1.9, 3.3, 4.2).
  ; Sustituye al valor fijo 108 CFU de v2.
  set maintenance-load (10 ^ (random-pert 0 1.9 3.3 4.2))
  ; Un evento de mantenimiento por semana, repartido aleatoriamente.
  set maintenance-time n-values time-of-simulation [ w -> (w * 168) + random 167 ]

  ; Carga de Lm depositada por cada evento `random-noise`.
  ; Ref: EnABLe Table 2 (Zoellner et al. 2019): N_r ~ 10^PERT(0, 2.7, 4, 5)
  ; mediana 10^2.7 = 501 CFU; IC95% [50, 6431].
  set random-load 10 ^ random-pert 0.2 3.3 3.7 3.3

  ; Probabilidad de evento aleatorio por tick (Bernoulli, identico a EnABLe).
  ; Ref: EnABLe Table 2: p_r ~ 10^PERT(-3.4, -2, -1.2, 4) -> mediana 0.01.
  set p-random-noise (10 ^ (random-pert -3.4 -2 -1.2 4))

  ; Probabilidad de introduccion desde zone-4 por tick (Bernoulli).
  ; Ref: EnABLe Table 2: p_z ~ 10^PERT(-3.4, -2, -1.2, 4) -> mediana 0.01.
  set p-zone4-intro (10 ^ (random-pert -2.3 -0.9 -0.2 4.8)) * 100

  ; Carga de Lm introducida en cada evento zone-4.
  ; Ref: EnABLe Table 2: N_z ~ 10^PERT(0, 0.7, 2, 4.6) -> mediana 10 CFU.
  ; v5.2: N_z de Sullivan et al. (2021) / Fruit_EnABLe_A: 10^PERT(0, 1.9, 3.3, 4.2).
  set zone4-load (10 ^ (random-pert 0 1.9 3.3 4.2))

  set total-sa 10000000

  ; -----------------------------------------------------------
  ; TIEMPOS DE MUESTREO Y PREVALENCIA INICIAL
  ; -----------------------------------------------------------
  ; Snapshot semanal en h=9 del lunes (un punto por semana).
  set collect-time n-values time-of-simulation [ w -> 9 + 168 * w ]
  ; initial-zone-prevalence lo aporta el SLIDER de interfaz (default 15).
  ; setup-submodel-params NO lo sobrescribe -> BehaviorSpace puede variarlo.

  ; Contadores de eventos (reset al inicio de cada corrida)
  set maintenance-event  0
  set floor-introduction 0
  set introduction-raw   0
  set sum-raw-load       0
  set sum-raw-transfer   0
  set zone-to-zone       0
  set avg-listeria-transferred 0
  set employee-fcs       0
  set nfcs-fcs           0
  set condensation-drip  0
  set patch-to-patch     0
  set zone-to-floor-events 0

  ; -----------------------------------------------------------
  ; MUESTREO: dia y contadores
  ; -----------------------------------------------------------
  ; sample-day (chooser) elige dia de la semana. Default: Friday (5).
  set sample-day-num day-name-to-num sample-day
  set sample-event-count 0
  set sample-records []
  set sample-n-z1-pre 0    set sample-n-z2-pre 0    set sample-n-z3-pre 0
  set sample-n-z1-post 0   set sample-n-z2-post 0   set sample-n-z3-post 0
  set sample-pos-z1-pre 0  set sample-pos-z2-pre 0  set sample-pos-z3-pre 0
  set sample-pos-z1-post 0 set sample-pos-z2-post 0 set sample-pos-z3-post 0
  set sample-n-dump 0   set sample-n-clean 0   set sample-n-pack 0
  set sample-pos-dump 0 set sample-pos-clean 0 set sample-pos-pack 0

  ; -----------------------------------------------------------
  ; SEMANTICA DE p-water Y p-traffic (alineada con Fruit_EnABLe_A.nlogo)
  ; -----------------------------------------------------------
  ; p-water  (humedad del suelo, leida de water_{low|medium|high}.txt):
  ;   0  = fuera de planta (sin parche definido)
  ;   1  = suelo seco
  ;   2  = suelo humedo (residuo de agua, condensacion, salpicadura)
  ;   3  = agua visible / charco (alrededor de drenajes, durante produccion)
  ;   4  = agua de limpieza post-clean (transitorio; seca a 1 en dry-water)
  ;   5  = punto de entrada (puerta / muelle de carga) — no usado en mapas actuales
  ;   6  = reservado
  ;   35 = floor-wall-juncture / pared (no limpiable; nicho persistente)
  ;
  ; p-traffic (trafico humano/equipo, leido de traffic_{low|medium|high}.txt):
  ;   0  = sin trafico
  ;   1  = trafico bajo  (~12 contactos/h)
  ;   2  = trafico medio
  ;   3  = trafico alto  (~60 contactos/h)
  ;   5  = punto de entrada
  ;   6  = reservado
  ;   35 = pared / fuera de planta
  ;
  ; Refs:
  ;   - Chambers IV et al. (2009). "Foodservice sanitation": tasas de contacto.
  ;   - Sullivan G., Wiedmann M. (2021). Compr. Rev. Food Sci. Food Saf.
  ;   - Fruit_EnABLe_A.nlogo (CPS 2019 OpenData).

  ; Parametros de difusion por suelo
  ; Probabilidad base de spread parche->parche por trafico (Chambers 2009).
  set p-patch-spread (random-pert 0.03 0.25 0.65 4)
  ; Probabilidad base de spread por agua (asumido EnABLe).
  set p-water-spread (randomfloat-in-range 0.01 0.05)
  ; Coeficiente de transferencia parche->parche (% de la carga que viaja).
  set spread-tc      (randomfloat-in-range 0 5)
  ; Tasas de contacto/h por nivel de trafico (Chambers 2009).
  set traffic-high   60
  set traffic-low    12
  set traffic-neg    0.2

  ; Probabilidad de caida de producto al suelo desde superficies food-contact (Z1).
  ; Distribucion U(5, 10) % por zona-tick (CPS 2019 expert elicitation).
  ; Ref: Fruit_EnABLe_A.nlogo; Sullivan G., Wiedmann M. (2021).
  ;      Para productos especialmente pegajosos (e.g. salmon ahumado) usar U(20, 40).
  set p-food-dropped (randomfloat-in-range 5 10)

  ; -----------------------------------------------------------
  ; CONDENSACION
  ; -----------------------------------------------------------
  ; Probabilidad de que una gota de condensacion caiga en un tick.
  ; Valor asumido U(0, 2) siguiendo la convencion de Fruit_EnABLe_A.nlogo
  ; (CPS 2019, Sullivan et al. 2021). Escala: % por parche por tick.
  set p-condensation randomfloat-in-range 0 2

  ; Marcar huella de mezzanine: parches en radio de 5 parches alrededor
  ; de cada zona z-item-name="mezzanine". Estos parches reciben
  ; m-height > 0 y participan en la acumulacion/goteo de suelo de mezzanine.
  if any? zones with [z-item-name = "mezzanine"] [
    let mezz-radius 5
    ask zones with [z-item-name = "mezzanine"] [
      ask patches in-radius mezz-radius [
        set m-height [z-height] of myself
      ]
    ]
  ]

  ; -----------------------------------------------------------
  ; TRANSFERENCIA SUELO -> EQUIPO (acero inox y carton)
  ; -----------------------------------------------------------
  ; Ref: Hoelzer K. et al. (2012), ya citado.
  ; Producto del coeficiente carton->plastico (c2p) y de la fraccion de
  ; transferencia a SS / a carton.
  let c2p randomfloat-in-range 0.0011 0.1698
  set floor-to-ss-tc c2p * randomfloat-in-range 0.0053 0.2373
  set floor-to-cb-tc c2p * randomfloat-in-range 0.0056 0.1356

  reset-lists
  setup-transfer-params
end

to reset-lists
  set concentration-list []
  set time-contaminated-list []
  set max-consec-contam-list []
  set time-detect-list []
  set max-consec-detect-list []
end

to setup-transfer-params
  set p-transfer []
  let i 0
  while [ i < 4 ] [
    let row []
    let j 0
    while [ j < 4 ] [
      let mn (matrix:get expert-link-min-matrix i j)
      let ml (matrix:get expert-link-ml-matrix i j)
      let mx (matrix:get expert-link-max-matrix i j)
      set row lput (random-pert mn ml mx 4) row
      set j j + 1
    ]
    set p-transfer lput row p-transfer
    set i i + 1
  ]
  set p11 item 0 item 0 p-transfer  set p12 item 1 item 0 p-transfer
  set p13 item 2 item 0 p-transfer  set p14 item 3 item 0 p-transfer
  set p21 item 0 item 1 p-transfer  set p22 item 1 item 1 p-transfer
  set p23 item 2 item 1 p-transfer  set p24 item 3 item 1 p-transfer
  set p31 item 0 item 2 p-transfer  set p32 item 1 item 2 p-transfer
  set p33 item 2 item 2 p-transfer  set p34 item 3 item 2 p-transfer
  set p41 item 0 item 3 p-transfer  set p42 item 1 item 3 p-transfer
  set p43 item 2 item 3 p-transfer  set p44 item 3 item 3 p-transfer

  let mu11 matrix:get stype-tc-matrix 0 0  let sd11 matrix:get stype-std-matrix 0 0
  let mu12 matrix:get stype-tc-matrix 0 1  let sd12 matrix:get stype-std-matrix 0 1
  let mu13 matrix:get stype-tc-matrix 0 2  let sd13 matrix:get stype-std-matrix 0 2
  let mu14 matrix:get stype-tc-matrix 0 3  let sd14 matrix:get stype-std-matrix 0 3
  let mu15 matrix:get stype-tc-matrix 0 4  let sd15 matrix:get stype-std-matrix 0 4
  let mu21 matrix:get stype-tc-matrix 1 0  let sd21 matrix:get stype-std-matrix 1 0
  let mu22 matrix:get stype-tc-matrix 1 1  let sd22 matrix:get stype-std-matrix 1 1
  let mu24 matrix:get stype-tc-matrix 1 3  let sd24 matrix:get stype-std-matrix 1 3
  let mu25 matrix:get stype-tc-matrix 1 4  let sd25 matrix:get stype-std-matrix 1 4
  let mu31 matrix:get stype-tc-matrix 2 0  let sd31 matrix:get stype-std-matrix 2 0
  let mu34 matrix:get stype-tc-matrix 2 3  let sd34 matrix:get stype-std-matrix 2 3
  let mu41 matrix:get stype-tc-matrix 3 0  let sd41 matrix:get stype-std-matrix 3 0
  let mu42 matrix:get stype-tc-matrix 3 1  let sd42 matrix:get stype-std-matrix 3 1
  let mu43 matrix:get stype-tc-matrix 3 2  let sd43 matrix:get stype-std-matrix 3 2
  let mu51 matrix:get stype-tc-matrix 4 0  let sd51 matrix:get stype-std-matrix 4 0
  let mu52 matrix:get stype-tc-matrix 4 1  let sd52 matrix:get stype-std-matrix 4 1

  set tc []
  set tc lput (list (random-normal mu11 sd11) (10 ^ random-normal mu12 sd12) (10 ^ random-normal mu13 sd13) (10 ^ random-normal mu14 sd14) (random-normal mu15 sd15)) tc
  set tc lput (list (10 ^ random-normal mu21 sd21) (10 ^ random-normal mu22 sd22) 0 (10 ^ random-normal mu24 sd24) (random-normal mu25 sd25)) tc
  set tc lput (list (10 ^ random-normal mu31 sd31) 0 0 (10 ^ random-normal mu34 sd34) 0) tc
  set tc lput (list (10 ^ random-normal mu41 sd41) (10 ^ random-normal mu42 sd42) (10 ^ random-normal mu43 sd43) 0 0) tc
  set tc lput (list (random-normal mu51 sd51) (random-normal mu52 sd52) 0 0 0) tc

  set tc11 item 0 item 0 tc  set tc12 item 1 item 0 tc  set tc13 item 2 item 0 tc
  set tc14 item 3 item 0 tc  set tc15 item 4 item 0 tc
  set tc21 item 0 item 1 tc  set tc22 item 1 item 1 tc
  set tc24 item 3 item 1 tc  set tc25 item 4 item 1 tc
  set tc31 item 0 item 2 tc  set tc34 item 3 item 2 tc
  set tc41 item 0 item 3 tc  set tc42 item 1 item 3 tc  set tc43 item 2 item 3 tc
  set tc51 item 0 item 4 tc  set tc52 item 1 item 4 tc
end

; ===========================================================
;  ENVIRONMENT
; ===========================================================

to setup-environment
  update-water "low"
  update-traffic "no"
  run environment-view
  ; Inicializar variables de techo y mezzanine en todos los parches.
  ; La huella de mezzanine se marca en setup-submodel-params una vez que
  ; mezzanine-zones existen y el radio esta definido.
  ask patches [
    set c-listeria 0  set c-listeria-concentration 0  set c-water 1
    set m-floor-listeria 0  set m-floor-listeria-concentration 0
    set m-water 1  set m-height 0
    if p-area = 0 [ set p-area 625 ]  ; fallback para parches sin zona
  ]
end

to update-water [ level ]
  load-patch-matrix (word "water_" level ".txt") "water"
  water
  ; Sincronizar c-water (techo) y m-water (suelo mezzanine) con el nivel de agua.
  ; Solo parches dentro de planta (p-water > 0 y != 35).
  ; Ref: Fruit_EnABLe_A.nlogo (Sullivan et al. 2021).
  if level = "high" [
    ask patches with [p-water > 0 and p-water != 35] [ set c-water 3 ]
    ask patches with [m-height > 0] [ set m-water 3 ]
  ]
  if level = "medium" [
    ask patches with [p-water > 0 and p-water != 35] [ set c-water 2 ]
    ask patches with [m-height > 0] [ set m-water one-of [1 2] ]
  ]
  if level = "low" [
    ask patches with [p-water > 0 and p-water != 35] [ set c-water 1 ]
    ask patches with [m-height > 0] [ set m-water 1 ]
  ]
end

; v5.2: el suelo de la planta se mantiene humedo (mapa water_high) durante toda
; la jornada (h8-21). Techo y mezzanine siguen el nivel del evento (`level`), como en v5.1.
to update-water-floor-wet [ level ]
  update-water level
  if level != "high" [
    load-patch-matrix "water_high.txt" "water"
    water
  ]
end

; v5.2: TRUE si la hora siguiente pertenece a otro evento (ultima hora del bloque).
to-report last-hour-of-event?
  let h ticks mod 24
  report (h = 23) or (item (h + 1) operation-schedule != current-event)
end

to update-traffic [ level ]
  ifelse level = "no" [
    ask patches [ set p-traffic 0 ]
  ] [
    load-patch-matrix (word "traffic_" level ".txt") "traffic"
  ]
end

to load-patch-matrix [ filename target-variable ]

  let expected-width  (max-pxcor - min-pxcor + 1)
  let expected-height (max-pycor - min-pycor + 1)

  if debug? [
    output-print (word "Loading " filename)
    output-print (word "Expected matrix size: " expected-height " rows x " expected-width " columns")
  ]

  file-close-all

  if not file-exists? filename [
    output-print (word "ERROR: file not found: " filename)
    stop
  ]

  file-open filename

  let row 0

  while [ not file-at-end? ] [

    let line trim file-read-line

    if line != "" [

      let values []

      carefully [
        ;; Lee filas separadas por tabuladores o espacios.
        set values read-from-string (word "[" line "]")
      ] [
        output-print (word "ERROR reading matrix row " row " in " filename ": " error-message)
      ]

      if length values != expected-width [
        output-print (word "WARNING: " filename " row " row
                           " has " length values
                           " values, expected " expected-width)
      ]

      if row < expected-height [

        let col 0

        while [ col < length values and col < expected-width ] [

          let v item col values

          ;; File matrix orientation:
          ;; fila 0 = fila superior del mundo de NetLogo = max-pycor
          ;; columna 0 = columna izquierda del mundo de NetLogo = min-pxcor
          let px min-pxcor + col
          let py max-pycor - row

          ask patch px py [
            if target-variable = "water" [
              set p-water v
            ]

            if target-variable = "traffic" [
              set p-traffic v
            ]
          ]

          set col col + 1
        ]
      ]

      set row row + 1
    ]
  ]

  file-close

  if row != expected-height [
    output-print (word "WARNING: " filename " has " row
                       " rows, expected " expected-height)
  ]

end

to water
  ask patches with [ p-niche? = true ] [ set p-water 3 ]   ; v5.2: nichos de suelo siempre humedos
  ask patches [ p-water-recolor ]
end

; v5.2: nichos de suelo (grietas, uniones suelo-pilar) leidos de floor_niches.txt
; (tab: pxcor pycor nombre). Como los nichos de equipo Z3: no limpiables, siempre
; humedos (p-water = 3, crecen y participan en la difusion por agua y trafico).
to import-floor-niches
  ask patches [ set p-niche? false ]
  if not file-exists? "floor_niches.txt" [
    if debug? [ output-print "floor_niches.txt no encontrado; sin nichos de suelo." ]
    stop
  ]
  file-open "floor_niches.txt"
  if not file-at-end? [ let header file-read-line ]
  while [ not file-at-end? ] [
    let line file-read-line
    if length trim line > 0 [
      let parts split line "\t"
      let px read-from-string item 0 parts
      let py read-from-string item 1 parts
      ask patch px py [ set p-niche? true  set p-water 3 ]
    ]
  ]
  file-close
  if debug? [ output-print (word "floor niches: " count patches with [ p-niche? = true ]) ]
end

to traffic
  ask patches [ p-traffic-recolor ]
end

; ===========================================================
;  WEEKLY SCHEDULE
; ===========================================================

to setup-weekly-schedule
  file-close-all
  file-open "hourly-events.csv"
  set schedule-day1 map [ x -> trim x ] (csv:from-row file-read-line)  ; Monday
  set schedule-day2 map [ x -> trim x ] (csv:from-row file-read-line)  ; Tuesday   (deep-clean)
  set schedule-day3 map [ x -> trim x ] (csv:from-row file-read-line)  ; Wednesday
  set schedule-day4 map [ x -> trim x ] (csv:from-row file-read-line)  ; Thursday
  set schedule-day5 map [ x -> trim x ] (csv:from-row file-read-line)  ; Friday    (deep-clean)
  set schedule-day6 map [ x -> trim x ] (csv:from-row file-read-line)  ; Saturday
  set schedule-day7 map [ x -> trim x ] (csv:from-row file-read-line)  ; Sunday
  file-close
end

to set-operation-schedule
  if day = 1 [ set operation-schedule schedule-day1 ]
  if day = 2 [ set operation-schedule schedule-day2 ]
  if day = 3 [ set operation-schedule schedule-day3 ]
  if day = 4 [ set operation-schedule schedule-day4 ]
  if day = 5 [ set operation-schedule schedule-day5 ]
  if day = 6 [ set operation-schedule schedule-day6 ]
  if day = 7 [ set operation-schedule schedule-day7 ]
end

; ===========================================================
;  ZONE & LISTERIA SETUP
; ===========================================================

to zones-setup
  set z-listeria 0  set z-listeria-concentration 0
  set z-water z-default-water  set z-prev 0
  set z-time-contaminated 0  set z-max-consec-contam 0
  set z-time-detect 0        set z-max-consec-detect 0
  set z-contam-counter 0     set z-prev-counter 0
  set z-contacts 0  set z-transfers 0
  set z-food 0  set z-maintenance 0  set z-niches-established 0
  set z-zone4 0  set z-random 0  set z-conc-sum 0
  set z-sampled? false  set z-resample? false

  if z-category = 1 [ set shape "circle"   set size 1.2 set color red    ]
  if z-category = 2 [ set shape "triangle" set size 1.2 set color orange ]
  if z-category = 3 [ set shape "square"   set size 1.0 set color gray   ]
  if z-item-name = "employee" [ set shape "person" set size 2.5 set color black set hidden? true ]

  set z-out-links      count my-out-contact-links
  set z-in-links       count my-in-contact-links
  set z-undirected-links count my-proximity-links
  set p-area 625
end

to listeria-setup
  set color yellow  set shape "bug"  set size 0.8
end

to seed-initial-contamination
  ;; La contaminacion inicial se asigna a los agentes (zonas), no a tortugas listeria libres.
  ;; Las tortugas listeria amarillas solo marcan visualmente las zonas contaminadas.
  ask listeria [ die ]
  let n-targets round ((initial-zone-prevalence / 100) * count zones)
  if n-targets > count zones [ set n-targets count zones ]

  if n-targets > 0 [
    ask n-of n-targets zones [
      set z-listeria 100
      set z-listeria-concentration z-listeria / z-area
      hatch-listeria 1 [
        listeria-setup
        setxy [xcor] of myself [ycor] of myself
      ]
    ]
  ]
end

; ===========================================================
;  MAIN LOOP
; ===========================================================

to go
  if not any? turtles [
    output-print "STOP: no turtles were created. Check import-attributes and agents_smartlist.txt."
    stop
  ]
  if not any? zones [
    output-print "STOP: no zones were created. Check import-attributes and agents_smartlist.txt."
    stop
  ]

  if debug? and ticks < 5 [
    output-print (word "GO tick=" ticks " zones=" (count zones) " contact-links=" (count contact-links) " proximity-links=" (count proximity-links) " contaminated-zones=" (count zones with [ z-listeria > 0 ]))
  ]

  if ticks mod 168 =   0 [ output-print (word "Week " week " - Monday")    ]
  if ticks mod 168 =  24 [ output-print "Tuesday"   ]
  if ticks mod 168 =  48 [ output-print "Wednesday" ]
  if ticks mod 168 =  72 [ output-print "Thursday"  ]
  if ticks mod 168 =  96 [ output-print "Friday"    ]
  if ticks mod 168 = 120 [ output-print "Saturday"  ]
  if ticks mod 168 = 144 [ output-print "Sunday"    ]

  increment-contam-time
  increment-detectable-time

  if ticks mod 24 = 0 [
    set day (day + 1)
    set-operation-schedule
    set operation-time 0
    set clean-time 0
  ]

  if ticks mod 168 = 0 [
    set week (week + 1)
    set day 1
    set-operation-schedule   ; v5.2 (M8): antes el lunes conservaba el horario del domingo (day = 8)
    if week = (time-of-simulation + 1) [
      set final-plant-prevalence (
        (count zones with [z-listeria-concentration > 0.1  and z-area <= 100] +
         count zones with [z-listeria-concentration > 0.016 and z-area > 100]) /
        max (list 1 count zones) * 100
      )
      ; export-files? (switch, default true) conserva el comportamiento
      ; historico en corridas unicas (interfaz/headless). Se apaga en el
      ; experimento de sensibilidad raw_tc_sensitivity_prior porque,
      ; bajo BehaviorSpace en PARALELO, varias corridas con la MISMA semilla
      ; (distinto escenario mu-tc) escribirian el MISMO fichero a la vez
      ; (report_seed*, sampling_seed*_v5.csv, ...) -> colision/corrupcion.
      ; Las metricas del SA se capturan via la tabla de BehaviorSpace.
      if export-files? [
        export-report
        export-sampling-csv
        export-validation-weekly-csv
      ]
      if export-states? or export-episodes? [ finish-export ]   ; MUESTREO
      stop
    ]
  ]

  set-hourly-event

  ; Eventos de muestreo en el dia configurado (chooser sample-day, default
  ; Friday). El estado de limpieza se pasa EXPLICITAMENTE segun la hora,
  ; alineado con el horario del viernes (hourly-events.csv fila 5):
  ;   produccion h9-15, reduced h16, blowdown h17, deep-clean h20-21.
  ;   - pre-clean  -> h=15 (fin de produccion, antes del turno de limpieza)
  ;   - post-clean -> h=22 (tras completar el deep-clean de h20-21)
  let h ticks mod 24
  if day = sample-day-num and h = 15 and sample-pre-clean?  [ sample 0 ]
  if day = sample-day-num and h = 22 and sample-post-clean? [ sample 1 ]

  ; Muestreo de VALIDACION estilo Sullivan (plan enriquecido por zona real).
  ; Pre-clean h=15, post-clean h=22, el dia configurado (Friday por defecto).
  if validation-sampling? and day = sample-day-num and h = 15 [ validation-sample 0 ]
  if validation-sampling? and day = sample-day-num and h = 22 [ validation-sample 1 ]
  ; Muestreo de parches de suelo por coordenada (validation_floor_plan.txt)
  if val-floor-sampling? and day = sample-day-num and h = 15 [ validation-floor-sample 0 ]
  if val-floor-sampling? and day = sample-day-num and h = 22 [ validation-floor-sample 1 ]

  ; MUESTREO: instantaneas (PRE h8, H4 h12, END h15, POST h22 de cada dia de produccion) y
  ; episodios por punto, con el estado al inicio del tick (como el muestreo de validacion).
  if export-episodes? [ track-episodes ]
  if export-states? and day <= 5 [
    if h = 8  [ record-states "PRE" ]
    if h = 12 [ record-states "H4" ]
    if h = 15 [ record-states "END" ]
    if h = 22 [ record-states "POST" ]
  ]

  ; Caracterizacion Sullivan: prevalencia por zona en 4 fases de la jornada del
  ; dia de muestreo, dentro de la ventana de meseta (ultimas 4 semanas). Se mide
  ; en el mismo punto que el muestreo de validacion (snapshot al inicio de la hora).
  if day = sample-day-num and week > (time-of-simulation - 4) [
    if h = 8  [ capture-phase "pre"  set phase-days (phase-days + 1) ]
    if h = 9  [ capture-phase "beg" ]
    if h = 12 [ capture-phase "mid" ]
    if h = 15 [ capture-phase "end" ]
  ]

  grow
  ; Evento raro de fondo (random-noise): Bernoulli identico a EnABLe.
  if random-float 1 < p-random-noise [ random-noise ]
  run-event
  decay-niches
  update-listeria
  dry-water

  run environment-view

  if member? ticks collect-time [
    ask zones with [ z-area <= 100 ] [ ifelse z-listeria-concentration > 0.1  [ set z-prev 1 ] [ set z-prev 0 ] ]
    ask zones with [ z-area >  100 ] [ ifelse z-listeria-concentration > 0.016 [ set z-prev 1 ] [ set z-prev 0 ] ]
    monitor-all
    monitor-turtles
  ]

  if ticks = ((time-of-simulation * 168) - 2) [ monitor-time ]

  tick
end

to set-hourly-event
  let hour ticks mod 24
  set current-event item hour operation-schedule
end

to run-event
  let employees zones with [ z-item-name = "employee" ]

  ; Trafico por hora del dia
  let h ticks mod 24
  ; v5.2: el trafico depende del evento (sin trafico en horas `empty`, p.ej. sabado y
  ; domingo sin produccion) y es reducido (low) en la ultima hora de produccion y en
  ; la produccion reducida (h15-16).
  ifelse current-event = "empty" [ set traffic-level "no" update-traffic "no" ] [
    if h >= 0  and h < 8  [ set traffic-level "no"     update-traffic "no"     ]
    if h >= 8  and h < 9  [ set traffic-level "low"    update-traffic "low"    ]
    if h >= 9  and h < 14 [ set traffic-level "high"   update-traffic "high"   ]
    if h >= 14 and h < 15 [ set traffic-level "medium" update-traffic "medium" ]
    if h >= 15 and h < 17 [ set traffic-level "low"    update-traffic "low"    ]
    if h >= 17 and h < 20 [ set traffic-level "no"     update-traffic "no"     ]
    if h >= 20 and h < 22 [ set traffic-level "low"    update-traffic "low"    ]
    if h >= 22             [ set traffic-level "no"     update-traffic "no"     ]
  ]
  set operation-time (operation-time + 1)

  ; ---- empty ------------------------------------------------
if current-event = "empty" [
  ask employees [
    set hidden? true
    ask my-proximity-links [ set hidden? true ]
    ask listeria-here [ die ]
    set z-listeria 0  set z-listeria-concentration 0
  ]
  ; Secar todos los zones excepto desagüe (siempre húmedos por naturaleza)
  ask zones with [
    z-item-name != "drain" and
    z-item-name != "drain-long" and
    z-item-name != "drain-long-in"
  ] [ set z-water 1 ]
  ; v5.2: el suelo solo se seca al terminar la jornada (tras la limpieza, h22).
  ; En el hueco h18-19 entre blowdown y limpieza el suelo sigue humedo.
  ifelse h >= 18 and h < 20 and member? "production" operation-schedule
    [ update-water-floor-wet "low" ] [ update-water "low" ]
]

  ; ---- pre-op -----------------------------------------------
 if current-event = "pre-op" [
  ask employees [ set hidden? false  ask my-proximity-links [ set hidden? false ] ]
  ; Restaurar humedad de todos los zones a su estado operacional por defecto
  ask zones [ set z-water z-default-water ]
  update-water-floor-wet "medium"   ; v5.2
  zone4-introduction
  condensation
]

  ; ---- production -------------------------------------------
  if current-event = "production" [
    ask employees [ set hidden? false  ask my-proximity-links [ set hidden? false ] ]
    update-water "high"
    raw-material-introduction
    ; SUELO DINAMICO (como EnABLe / Sullivan et al. 2021):
    ; Por defecto (floor-exogenous-intro? = OFF) el suelo es un compartimento
    ; dinamico puro: se contamina de forma emergente (random-noise 85%, zone4,
    ; zone-to-floor, condensation), se disemina suelo<->suelo (patch-spread-*) y
    ; actua como reservorio ambiental AGUAS ABAJO, sin inyeccion exogena al equipo
    ; (EnABLe no tiene via ascendente suelo->equipo). Activar el switch reintroduce
    ; la via exogena `floor-to-equipment-introduction` (reservorio floor-conc), que
    ; NO es fiel a EnABLe y se conserva solo por reproducibilidad de resultados previos.
    if floor-exogenous-intro? [ floor-to-equipment-introduction ]
    plant-zone-spread
    zone-to-floor
    patch-spread-traffic
    patch-spread-water
    zone4-introduction
    condensation
  ]

  ; ---- reduced-production -----------------------------------
  if current-event = "reduced-production" [
    ask employees [ set hidden? false  ask my-proximity-links [ set hidden? false ] ]
    update-water-floor-wet "medium"   ; v5.2
    plant-zone-spread
    zone-to-floor
    patch-spread-traffic
    patch-spread-water
    zone4-introduction
    condensation
  ]

  ; ---- blowdown-disassembly ---------------------------------
  if current-event = "blowdown-disassembly" [
    update-water "high"
    ask zones with [ z-cleanable? ] [ set z-water 4 ]
    plant-zone-spread
    patch-spread-water
    patch-spread-traffic
    condensation
  ]

  ; ---- routine clean ----------------------------------------
if current-event = "clean" [
  update-water-floor-wet "medium"   ; v5.2
  ; v5.2: la reduccion se aplica una vez por turno, en la ultima hora del bloque de
  ; limpieza, cuando se aplica el sanitizante (como Fruit_EnABLe_A). En v5.1 se
  ; aplicaba en cada hora.
  if last-hour-of-event? [ clean-plant "clean" ]
  ; Después de limpiar, marcar zones limpiables como z-water=4 (se seca en dry-water)
  ; Zonas no limpiables (nichos) conservan z-default-water
  ask zones with [ z-cleanable? ] [ set z-water 4 ]
  set clean-time (clean-time + 1)
]

  ; ---- deep clean -------------------------------------------
if current-event = "deep-clean" [
  update-water "high"

  ; Limpieza profunda del viernes: prevalencia antes de la primera hora de limpieza
  if day = 5 and clean-time = 0 [
    let prev-before (
      (count zones with [z-listeria-concentration > 0.1  and z-area <= 100] +
       count zones with [z-listeria-concentration > 0.016 and z-area > 100]) /
      max (list 1 count zones) * 100
    )
    set friday-prev-before-clean lput (list week prev-before) friday-prev-before-clean
    if debug? [ output-print (word "Friday deep-clean BEFORE | week=" week " prev=" precision prev-before 2 "%") ]
  ]

  let applied? last-hour-of-event?
  if applied? [ clean-plant "deep-clean" ]   ; v5.2: una vez por turno (ultima hora)
  ask zones with [ z-cleanable? ] [ set z-water 4 ]
  set clean-time (clean-time + 1)

  ; Limpieza profunda del viernes: prevalencia despues de aplicar la limpieza
  if day = 5 and applied? [
    let prev-after (
      (count zones with [z-listeria-concentration > 0.1  and z-area <= 100] +
       count zones with [z-listeria-concentration > 0.016 and z-area > 100]) /
      max (list 1 count zones) * 100
    )
    set friday-prev-after-clean lput (list week prev-after) friday-prev-after-clean
    if debug? [ output-print (word "Friday deep-clean AFTER  | week=" week " prev=" precision prev-after 2 "%") ]
  ]
]

  ; ---- maintenance (rare event, 4 random times/month) ------
  if member? ticks maintenance-time [ maintenance-introduction ]
end

; ===========================================================
;  CONTAMINATION INTRODUCTION
; ===========================================================

; v5.1 (M6): cada cajon contaminado contamina la superficie de ENTRADA del
; producto (tanque de lavado de la zona de volcado), como `food-introduction`
; de Fruit_EnABLe_A.nlogo (sin filtro p11). En v5 el destino eran los operarios
; de volcado, condicionado por p11. Los operarios se contaminan ahora desde el
; tanque a traves de la red de enlaces.
to raw-material-introduction
  let contam-batches (random-binomial flow-rate raw-prevalence)
  let entry-surfaces zones with [ z-item-name = "tank" and z-location = "dumping-area" ]
  if not any? entry-surfaces [ set entry-surfaces zones with [ z-location = "dumping-area" and z-category = 1 ] ]
  if not any? entry-surfaces [ stop ]
  repeat contam-batches [
    ask one-of entry-surfaces [
      let load (raw-conc * batch-size)
      let xfer (random-binomial (round load) raw-tc)
      set z-listeria (z-listeria + xfer)
      set z-listeria-concentration (z-listeria / z-area)
      set z-food (z-food + 1)
      set introduction-raw   (introduction-raw + 1)
      set sum-raw-load       (sum-raw-load + load)
      set sum-raw-transfer   (sum-raw-transfer + xfer)
      if z-listeria > 0 and count listeria-here = 0 [
        hatch-listeria 1 [ listeria-setup setxy xcor ycor ]
      ]
    ]
  ]
end

to floor-to-equipment-introduction
  if random 100 < 25 [
    if random-float 1 < floor-prevalence [
      let target one-of zones with [
        z-location = "dumping-area" or z-location = "clean-room"
      ]
      if target != nobody [
        ask target [
          let ftc ifelse-value (z-material-category = 3) [ floor-to-cb-tc ] [ floor-to-ss-tc ]
          let xfer (random-binomial (round floor-conc) ftc)
          set z-listeria (z-listeria + xfer)
          set z-listeria-concentration (z-listeria / z-area)
          set floor-introduction (floor-introduction + 1)
          if z-listeria > 0 and count listeria-here = 0 [
            hatch-listeria 1 [ listeria-setup setxy xcor ycor ]
          ]
        ]
      ]
    ]
  ]
end

to maintenance-introduction
  if random-float 100 >= 82.7 [
    ask one-of zones [
      set maintenance-event (maintenance-event + 1)
      let x count listeria-here
      set z-listeria (z-listeria + maintenance-load)
      set z-listeria-concentration (z-listeria / z-area)
      set z-maintenance (z-maintenance + 1)
      if z-listeria > 0 and x = 0 [
        hatch-listeria 1 [ listeria-setup setxy xcor ycor ]
      ]
    ]
  ]
end

; -----------------------------------------------------------
; RANDOM-NOISE: evento raro de fondo
; -----------------------------------------------------------
; Procedimiento adaptado de Fruit_EnABLe_A.nlogo (Zoellner et al. 2019,
; Sullivan et al. 2021). Cada disparo deposita una carga `random-load`
; CFU en techo, suelo o equipo, simulando contaminaciones de fondo
; (aerosoles, fugas, contacto fortuito no identificado).
; Reparto de destino IDENTICO a Sullivan et al. (2021) Tabla 2 (p_s):
;   techo  (ceiling layer, c-listeria) ... 0.05
;   suelo  (floor patch, p-listeria)   ... 0.85
;   equipo (cualquier zona)            ... 0.10
; Tanto el techo como el suelo se modelan ahora como capas de parche
; (c-listeria / p-listeria), por lo que el reparto del modelo CPS se
; reproduce literalmente.

to random-noise
  let r random-float 1
  ifelse r < 0.05 [
    ; ---- 5 %: techo (capa c-listeria sobre un parche interior) ----
    let target one-of patches with [ p-water > 0 and p-water != 35 ]
    if target != nobody [
      ask target [
        set c-listeria (c-listeria + random-load)
        if p-area > 0 [
          set c-listeria-concentration (c-listeria / p-area)
          if c-listeria-concentration > K [
            set c-listeria-concentration K
            set c-listeria round (K * p-area)
          ]
        ]
      ]
    ]
  ] [
    ifelse r < 0.90 [
      ; ---- 85 %: suelo (parche interior de planta) ----
      ; v5.2: como Fruit_EnABLe_A (`patches with [p-water != 0]`), la junta suelo-pared
      ; (p-water = 35, no limpiable) tambien recibe eventos -> nicho de suelo.
      let target one-of patches with [ p-water > 0 ]
      if target != nobody [
        ask target [
          let virgin? (p-listeria = 0 and c-listeria = 0 and m-floor-listeria = 0)
          set p-listeria (p-listeria + random-load)
          if p-area > 0 [ set p-listeria-concentration (p-listeria / p-area) ]
          if virgin? and p-listeria > 0 [
            sprout-listeria 1 [ listeria-setup setxy pxcor pycor ]
          ]
        ]
      ]
    ] [
      ; ---- 10 %: equipo (cualquier zona de la planta) ----
      let target one-of zones
      if target != nobody [
        ask target [
          let x count listeria-here
          set z-listeria (z-listeria + random-load)
          set z-random (z-random + 1)                 ; clustering: contaminado desde evento random
          set z-listeria-concentration (z-listeria / z-area)
          if z-listeria > 0 and x = 0 [
            hatch-listeria 1 [ listeria-setup setxy xcor ycor ]
            if not z-cleanable? [
              set z-niches-established (z-niches-established + 1)
            ]
          ]
        ]
      ]
    ]
  ]
end

; -----------------------------------------------------------
; ZONE4-INTRODUCTION: entrada desde "zone-4" (exterior planta)
; -----------------------------------------------------------
; Implementacion identica a EnABLe (Zoellner et al. 2019):
;   - Probabilidad Bernoulli por tick: p_z ~ 10^PERT(-3.4,-2,-1.2,4)
;   - Carga: N_z ~ 10^PERT(0,0.7,2,4.6) -> mediana 10 CFU
;   - Punto de entrada: parche con p-water = 5 (puerta / muelle de carga)
;     Estos parches estan marcados en water_low.txt (6 parches).
;     La zona objetivo es la mas cercana al parche de entrada (radio <= 3
;     parches = 75 cm). Si no hay zona en ese radio, se usa la mas
;     cercana de dumping-area como fallback.

to zone4-introduction
  ; v5.2: identico a `zone4-introduction` de Fruit_EnABLe_A.nlogo (Sullivan et al. 2021).
  ; Cada parche de puerta (p-water = 5) se evalua por separado con probabilidad
  ; p-zone4-intro (en %, comparada con random-float 100). Si hay introduccion, la carga
  ; va con igual probabilidad a un agente o a un parche de suelo (no junta suelo-pared)
  ; en un radio de 5 parches. En v5.1 se comparaba con random-float 1 (probabilidad
  ; efectiva = 1) y solo se evaluaba una puerta.
  ask patches with [ p-water = 5 ] [
    if random-float 100 < p-zone4-intro [
      let sites zones in-radius 5
      let spots patches in-radius 5 with [ p-water != 0 and p-water != 35 ]
      ifelse random 100 < 50 [
        if any? sites [
          ask one-of sites [
            let x count listeria-here
            set z-listeria (z-listeria + zone4-load)
            set z-zone4 (z-zone4 + 1)                    ; clustering: contaminado desde zone-4
            set z-listeria-concentration (z-listeria / z-area)
            if z-listeria > 0 and x = 0 [
              hatch-listeria 1 [ listeria-setup setxy xcor ycor ]
              if not z-cleanable? [
                set z-niches-established (z-niches-established + 1)
              ]
            ]
          ]
        ]
      ] [
        if any? spots [
          ask one-of spots [
            let virgin? (p-listeria = 0 and c-listeria = 0 and m-floor-listeria = 0)
            set p-listeria (p-listeria + zone4-load)
            if p-area > 0 [ set p-listeria-concentration (p-listeria / p-area) ]
            if virgin? and p-listeria > 0 [
              sprout-listeria 1 [ listeria-setup setxy pxcor pycor ]
            ]
          ]
        ]
      ]
    ]
  ]
end

; ===========================================================
;  DIFUSION POR SUELO (patch-spread)
; ===========================================================
; Dos vehiculos:
;   1) Trafico: zapatos / ruedas arrastran bacteria a parches vecinos
;      con trafico >= al actual. Probabilidad escala con el contact-rate
;      del nivel de trafico (60/h, 12/h, 0.2/h).
;   2) Agua: charcos visibles (p-water=3) dispersan al area de neighbors
;      que tambien sean charco o floor-wall-juncture.
;
; Mismo formalismo que Fruit_EnABLe_A.nlogo:
;   z = p-patch-spread * (1 / N-traffic-patches) * contact-rate * (M_out / M_in)
;   p_evento = 1 - exp(-z)
;   trans   = spread-tc / 100  (fraccion de p-listeria que viaja)
;
; Refs:
;   - Chambers IV J.D., Schmid I.E., Schaffner D.W. (2009). "Cross-contamination
;     during food preparation". J. Food Prot., 72(4): 875-880.
;   - Zoellner C., Ceres K., Ghezzi-Kopel K., Wiedmann M., Ivanek R. (2019).
;   - Sullivan G. et al. (2021). Compr. Rev. Food Sci. Food Saf., 20: 581-602.

; -----------------------------------------------------------
; ZONE-TO-FLOOR: caida de producto al suelo o suelo de mezzanine
; -----------------------------------------------------------
; Adaptacion del procedimiento `zone-to-patchBelow` de Fruit_EnABLe_A.nlogo.
; Durante produccion, las superficies food-contact (z-category=1) pueden
; perder producto (gotas, recortes, salpicaduras) que cae sobre el parche
; vecino. Si la zona esta por encima del mezzanine (z-height > altura del
; mezzanine = 150 cm) y existe un parche vecino bajo la huella del
; mezzanine, la carga se deposita en m-floor-listeria. En caso contrario,
; cae al suelo (p-listeria).
;
; Carga depositada por evento: N = z-listeria-concentration * 5  (5 cm^2)
; Fraccion transferida:          spread-tc / 100
; Probabilidad por zona y tick:  p-food-dropped (U(5, 10) %)
;
; Refs:
;   - Sullivan G. et al. (2021). Compr. Rev. Food Sci. Food Saf., 20: 581-602.
;   - Fruit_EnABLe_A.nlogo (CPS 2019 OpenData) — procedimiento zone-to-patchBelow.
;   - CPS 2019 expert elicitation (distribucion de p-food-dropped).

to zone-to-floor
  let mezz-height 150  ; altura de los mezzanines (cm) en nuestra planta
  let trans (spread-tc / 100)

  ask zones with [z-listeria > 1 and z-category = 1] [
    let N (z-listeria-concentration * 5)
    let xfer (N * trans)
    if xfer > 0 [
      let above-mezz? (z-height > mezz-height)
      let target nobody
      ifelse above-mezz? and any? neighbors with [m-height > 0] [
        ; Zona alta con huella de mezzanine debajo: cae sobre el mezzanine
        set target one-of neighbors with [m-height > 0]
      ] [
        ; Resto: cae al suelo de planta (parche interior)
        set target one-of neighbors with [p-water != 0 and p-water != 35]
      ]
      if target != nobody and (random-float 100 < p-food-dropped) [
        set z-listeria max (list 0 (z-listeria - xfer))
        set z-listeria-concentration (z-listeria / z-area)
        set zone-to-floor-events (zone-to-floor-events + 1)
        let lands-on-mezz? above-mezz? and ([m-height] of target > 0)
        ask target [
          ifelse lands-on-mezz? [
            let virgin? (p-listeria = 0 and c-listeria = 0 and m-floor-listeria = 0)
            set m-floor-listeria (m-floor-listeria + xfer)
            if p-area > 0 [
              set m-floor-listeria-concentration (m-floor-listeria / p-area)
            ]
            if virgin? and m-floor-listeria > 0 [
              sprout-listeria 1 [ listeria-setup setxy pxcor pycor ]
            ]
            ; La caida humedece el suelo del mezzanine
            if m-water < 2 [ set m-water 2 ]
          ] [
            let virgin? (p-listeria = 0 and c-listeria = 0 and m-floor-listeria = 0)
            set p-listeria (p-listeria + xfer)
            if p-area > 0 [
              set p-listeria-concentration (p-listeria / p-area)
            ]
            if virgin? and p-listeria > 0 [
              sprout-listeria 1 [ listeria-setup setxy pxcor pycor ]
            ]
            ; La caida humedece el parche de suelo
            if p-water < 2 [ set p-water 2 ]
          ]
        ]
      ]
    ]
  ]
end

to patch-spread-traffic
  ; Denominador global: nº de parches con trafico activo dentro de planta.
  let n-traffic-patches count patches with [
    p-traffic > 0 and p-traffic != 5 and p-traffic != 6 and p-traffic != 35
  ]
  if n-traffic-patches = 0 [ stop ]
  let p-i (1 / n-traffic-patches)
  let trans (spread-tc / 100)

  ; ---- Suelo de planta ----------------------------------------
  ask patches with [
    p-listeria-concentration > 1 and p-traffic > 0 and
    p-traffic != 5 and p-traffic != 6 and p-traffic != 35
  ] [
    let x p-traffic
    let M count neighbors with [p-water != 0 and p-water != 35]
    if M = 0 [ set M 1 ]
    let possible-patches neighbors with [
      p-traffic >= x and p-traffic != 5 and p-traffic != 6 and p-traffic != 35
    ]
    let num-patches count possible-patches
    if num-patches > 0 [
      let z 0
      ifelse x = 3
        [ set z (p-patch-spread * p-i * traffic-high * (num-patches / M)) ]
        [ ifelse x = 2
            [ set z (p-patch-spread * p-i * traffic-low * (num-patches / M)) ]
            [ set z (p-patch-spread * p-i * traffic-neg * (num-patches / M)) ] ]
      let p (1 - exp (- z)) * 100
      if random-float 100 < p [
        let N p-listeria
        let xfer (N * trans)
        set p-listeria max (list 0 (p-listeria - xfer))
        if p-area > 0 [ set p-listeria-concentration (p-listeria / p-area) ]
        ask one-of possible-patches [
          let y count listeria-here
          set patch-to-patch (patch-to-patch + 1)
          set p-listeria (p-listeria + xfer)
          if p-area > 0 [ set p-listeria-concentration (p-listeria / p-area) ]
          if p-listeria > 0 and y = 0 [
            sprout-listeria 1 [ listeria-setup setxy pxcor pycor ]
          ]
        ]
      ]
    ]
  ]

  ; ---- Suelo de mezzanine -------------------------------------
  ask patches with [m-floor-listeria > 0 and m-height > 0 and p-traffic > 0] [
    let x p-traffic
    let M count neighbors with [m-height > 0]
    if M = 0 [ set M 1 ]
    let possible-patches neighbors with [m-height > 0 and p-traffic >= x]
    let num-patches count possible-patches
    if num-patches > 0 [
      let z 0
      ifelse x = 3
        [ set z (p-patch-spread * p-i * traffic-high * (num-patches / M)) ]
        [ ifelse x = 2
            [ set z (p-patch-spread * p-i * traffic-low * (num-patches / M)) ]
            [ set z (p-patch-spread * p-i * traffic-neg * (num-patches / M)) ] ]
      let p (1 - exp (- z)) * 100
      if random-float 100 < p [
        let N m-floor-listeria
        let xfer (N * trans)
        set m-floor-listeria max (list 0 (m-floor-listeria - xfer))
        if p-area > 0 [ set m-floor-listeria-concentration (m-floor-listeria / p-area) ]
        ask one-of possible-patches [
          let y count listeria-here
          set patch-to-patch (patch-to-patch + 1)
          set m-floor-listeria (m-floor-listeria + xfer)
          if p-area > 0 [ set m-floor-listeria-concentration (m-floor-listeria / p-area) ]
          if m-floor-listeria > 0 and y = 0 [
            sprout-listeria 1 [ listeria-setup setxy pxcor pycor ]
          ]
        ]
      ]
    ]
  ]
end

to patch-spread-water
  let trans (spread-tc / 100)

  ; ---- Charcos en suelo de planta -----------------------------
  ; La carga se reparte uniformemente entre los neighbors con agua visible
  ; o floor-wall-juncture (p-water=35).
  ask patches with [p-listeria-concentration > 0 and p-water = 3] [
    let N round p-listeria-concentration
    let possible-patches neighbors with [p-water = 3 or p-water = 35]
    let num-patches count possible-patches
    if num-patches > 0 [
      let z p-water-spread * 100
      if (random-float 100 < z) or (N > K) [
        let xfer-per-patch ((trans * N) / num-patches)
        let xfer-total (trans * N)
        set p-listeria max (list 0 (p-listeria - xfer-total))
        if p-area > 0 [ set p-listeria-concentration (p-listeria / p-area) ]
        ask possible-patches [
          let y count listeria-here
          set patch-to-patch (patch-to-patch + 1)
          set p-listeria (p-listeria + xfer-per-patch)
          if p-area > 0 [ set p-listeria-concentration (p-listeria / p-area) ]
          if p-listeria > 0 and y = 0 [
            sprout-listeria 1 [ listeria-setup setxy pxcor pycor ]
          ]
        ]
      ]
    ]
  ]

  ; ---- Charcos en suelo de mezzanine --------------------------
  ask patches with [m-floor-listeria > 0 and m-height > 0 and m-water = 3] [
    let N round m-floor-listeria-concentration
    let possible-patches neighbors with [m-height > 0 and m-water = 3]
    let num-patches count possible-patches
    if num-patches > 0 [
      let z p-water-spread * 100
      if (random-float 100 < z) or (N > K) [
        let xfer-per-patch ((trans * N) / num-patches)
        let xfer-total (trans * N)
        set m-floor-listeria max (list 0 (m-floor-listeria - xfer-total))
        if p-area > 0 [ set m-floor-listeria-concentration (m-floor-listeria / p-area) ]
        ask possible-patches [
          let y count listeria-here
          set patch-to-patch (patch-to-patch + 1)
          set m-floor-listeria (m-floor-listeria + xfer-per-patch)
          if p-area > 0 [ set m-floor-listeria-concentration (m-floor-listeria / p-area) ]
          if m-floor-listeria > 0 and y = 0 [
            sprout-listeria 1 [ listeria-setup setxy pxcor pycor ]
          ]
        ]
      ]
    ]
  ]
end

; ===========================================================
;  CONDENSACION
; ===========================================================
; La planta presenta goteras continuas a lo largo de toda la linea
; de procesado. Dos mezzanines (z-item-name="mezzanine", clean-room)
; actuan como superficies intermedias que acumulan bacteria del aerosol
; procedente de abajo y gotean sobre las zonas debajo de ellos.
;
; Mecanismo de dos capas (fiel a Fruit_EnABLe_A.nlogo):
;   1. Techo (c-listeria): acumula bacteria por aerosolizacion durante
;      produccion humeda (0.1% de z-listeria por zona por tick).
;   2. Suelo de mezzanine (m-floor-listeria): acumula bacteria por
;      salpicadura desde las zonas debajo (0.5% / tick).
;   Goteo: gota de 2 ml = c/m-listeria-concentration * 2 CFU.
;   Probabilidad = p-condensation * (1 / N_parches_humedos).
;   Destino: zona con max z-height en el parche; si no hay zona, suelo.
;
; Ref: Sullivan G. et al. (2021). Compr. Rev. Food Sci. Food Saf., 20:581-602.
;      Fruit_EnABLe_A.nlogo (CPS 2019, parametro p-condensation asumido).

to condensation
  ; ---- 1. Aerosol -> acumulacion en techo ----------------------
  ; Durante produccion humeda (c-water >= 2), una fraccion de bacteria
  ; de las zonas del parche asciende como aerosol al techo.
  ; v5.1 (M4): la carga que sube al techo se RESTA de la zona de origen
  ; (conservacion de masa). En v5 se copiaba sin restarla. La transferencia se
  ; limita a la capacidad libre del techo (K * p-area) para no perder celulas.
  ask patches with [c-water >= 2 and p-water > 0 and p-water != 35] [
    ask zones-here with [ z-listeria > 0 ] [
      let cap max (list 0 ((K * [p-area] of patch-here) - [c-listeria] of patch-here))
      let aero min (list cap (round (z-listeria * 0.001)))
      if aero > 0 [
        set z-listeria (z-listeria - aero)
        set z-listeria-concentration (z-listeria / z-area)
        ask patch-here [ set c-listeria (c-listeria + aero) ]
      ]
    ]
    if p-area > 0 [ set c-listeria-concentration (c-listeria / p-area) ]
  ]

  ; ---- 2. Salpicadura -> acumulacion en suelo de mezzanine -----
  ; Parches bajo los mezzanines: la salpicadura directa es 5x mas
  ; eficiente que el aerosol de techo.
  ; v5.1 (M4): la carga salpicada se RESTA de la zona de origen, con el mismo
  ; limite de capacidad (K * p-area) en el suelo del mezzanine.
  ask patches with [m-height > 0 and m-water >= 2] [
    ask zones-here with [ z-listeria > 0 ] [
      let cap max (list 0 ((K * [p-area] of patch-here) - [m-floor-listeria] of patch-here))
      let splash min (list cap (round (z-listeria * 0.005)))
      if splash > 0 [
        set z-listeria (z-listeria - splash)
        set z-listeria-concentration (z-listeria / z-area)
        ask patch-here [ set m-floor-listeria (m-floor-listeria + splash) ]
      ]
    ]
    if p-area > 0 [ set m-floor-listeria-concentration (m-floor-listeria / p-area) ]
  ]

  ; ---- 3. Goteo techo -> zonas / suelo -------------------------
  ; Solo desde parches humedos con bacteria en techo.
  let possible-ceiling count patches with [
    c-water >= 2 and c-listeria > 0 and p-water > 0 and p-water != 35
  ]
  if possible-ceiling > 0 [
    ask patches with [c-water >= 2 and c-listeria > 0 and p-water > 0 and p-water != 35] [
      if random-float 100 < (p-condensation * (1 / possible-ceiling)) [
        let N ifelse-value (p-area > 0) [ round (c-listeria-concentration * 2) ] [ 0 ]
        if N > 0 [
          set condensation-drip (condensation-drip + 1)
          set c-listeria max (list 0 (c-listeria - N))
          if p-area > 0 [ set c-listeria-concentration (c-listeria / p-area) ]
          ifelse any? zones-here [
            ask one-of zones-here with-max [z-height] [
              let x count listeria-here
              set z-listeria (z-listeria + N)
              set z-listeria-concentration (z-listeria / z-area)
              set z-water 2
              if z-listeria > 0 and x = 0 [
                hatch-listeria 1 [ listeria-setup setxy xcor ycor ]
                if not z-cleanable? [
                  set z-niches-established (z-niches-established + 1)
                ]
              ]
            ]
          ] [
            ; Sin zona en el parche: la gota cae al suelo
            set p-listeria (p-listeria + N)
            if p-area > 0 [ set p-listeria-concentration (p-listeria / p-area) ]
            if p-water < 2 [ set p-water 2 ]
          ]
        ]
      ]
    ]
  ]

  ; ---- 4. Goteo mezzanine -> zonas / suelo ----------------------
  let possible-mezzanine count patches with [m-height > 0 and m-floor-listeria > 0]
  if possible-mezzanine > 0 [
    ask patches with [m-height > 0 and m-floor-listeria > 0] [
      if random-float 100 < (p-condensation * (1 / possible-mezzanine)) [
        let N ifelse-value (p-area > 0) [ round (m-floor-listeria-concentration * 2) ] [ 0 ]
        if N > 0 [
          set condensation-drip (condensation-drip + 1)
          set m-floor-listeria max (list 0 (m-floor-listeria - N))
          if p-area > 0 [ set m-floor-listeria-concentration (m-floor-listeria / p-area) ]
          ifelse any? zones-here [
            ask one-of zones-here with-max [z-height] [
              let x count listeria-here
              set z-listeria (z-listeria + N)
              set z-listeria-concentration (z-listeria / z-area)
              set z-water 2
              if z-listeria > 0 and x = 0 [
                hatch-listeria 1 [ listeria-setup setxy xcor ycor ]
                if not z-cleanable? [
                  set z-niches-established (z-niches-established + 1)
                ]
              ]
            ]
          ] [
            set p-listeria (p-listeria + N)
            if p-area > 0 [ set p-listeria-concentration (p-listeria / p-area) ]
            if p-water < 2 [ set p-water 2 ]
          ]
        ]
      ]
    ]
  ]
end

; ===========================================================
;  CONTAMINATION SPREAD
; ===========================================================

to plant-zone-spread
  ask zones with [ z-listeria > 0 ] [
    let N1 z-listeria
    let me [who] of self
    let zone-num  min (list (([z-category] of self) - 1) 3)
    let surf-num  min (list (([z-material-category] of self) - 1) 4)
    ;; La transferencia ocurre por los enlaces de contacto salientes (dirigidos) y los de proximidad (no dirigidos).
    let neighbor-zones (turtle-set out-link-neighbors proximity-link-neighbors)

    if any? neighbor-zones [
      ask neighbor-zones [
        let zone-num2 min (list (([z-category] of self) - 1) 3)
        let surf-num2 min (list (([z-material-category] of self) - 1) 4)

        let prob-12 (item zone-num2 (item zone-num p-transfer))
        let prob-21 (item zone-num (item zone-num2 p-transfer))
        if not (out-link-neighbor? myself or proximity-link-neighbor? myself) [ set prob-21 0 ]

        let trans-12 (item surf-num2 (item surf-num tc))
        let trans-21 (item surf-num (item surf-num2 tc))
        if trans-12 < 0 [ set trans-12 0 ]
        if trans-12 > 1 [ set trans-12 1 ]
        if trans-21 < 0 [ set trans-21 0 ]
        if trans-21 > 1 [ set trans-21 1 ]
        let N2 z-listeria
        let z count listeria-here
        let T12 0  let T21 0

        ifelse random-float 100 < prob-12 [
          set T12 trans-12
          ask myself [ set z-transfers (z-transfers + 1) ]
          ask self   [ set z-contacts  (z-contacts  + 1) ]
          set zone-to-zone (zone-to-zone + 1)
        ] [ set T12 0 ]

        ifelse random-float 100 < prob-21 [
          if [z-listeria] of self > 0 [
            set T21 trans-21
            ask self   [ set z-transfers (z-transfers + 1) ]
            ask myself [ set z-contacts  (z-contacts  + 1) ]
            set zone-to-zone (zone-to-zone + 1)
          ]
        ] [ set T21 0 ]

        let x11 (random-binomial N1 (1 - T12))
        let x21 (random-binomial N2 T21)
        set z-listeria (N1 + N2 - (x11 + x21))
        set z-listeria-concentration (z-listeria / [z-area] of self)
        if z-listeria-concentration > K [ set z-listeria-concentration K ]
        set z-listeria round (z-listeria-concentration * [z-area] of self)
        set N1 (x11 + x21)

        if [z-listeria] of self > 0 and z = 0 [
          hatch-listeria 1 [ listeria-setup setxy xcor ycor ]
          if not [z-cleanable?] of self [
            set z-niches-established (z-niches-established + 1)
          ]
        ]
      ]
    ]
    set z-listeria N1
    set z-listeria-concentration (z-listeria / z-area)
    if z-listeria-concentration > K [ set z-listeria-concentration K ]
    set z-listeria round (z-listeria-concentration * z-area)
  ]
end

; ===========================================================
;  CLEANING
; ===========================================================

to clean-plant [ clean-type ]
  ifelse clean-type = "deep-clean" [ set n-deep-cleans (n-deep-cleans + 1) ] [ set n-routine-cleans (n-routine-cleans + 1) ]   ; MUESTREO
  ask zones with [ z-item-name = "employee" ] [
    set hidden? true
    ask my-proximity-links [ set hidden? true ]
    ask listeria-here [ die ]
    set z-listeria 0  set z-listeria-concentration 0
  ]
  ifelse clean-type = "deep-clean" [
    ask zones with [ z-cleanable? ] [
      if random-float 100 < prob-cleanable-dcln [
        set z-listeria (random-binomial z-listeria all-dcln-reduction)
        set z-listeria-concentration (z-listeria / z-area)
      ]
    ]
    ; Equipo de CONTACTO no-limpiable (Z1: cutter, blades, dryer, tank): se
    ; desmonta y limpia en el deep-clean (blowdown-disassembly). No es
    ; harborage -> misma reduccion fuerte que un limpiable -> Z1 post ~= 0%.
    ask zones with [ not z-cleanable? and z-category = 1 and z-listeria > 0 ] [
      if random-float 100 < prob-cleanable-dcln [
        set z-listeria (random-binomial z-listeria all-dcln-reduction)
        set z-listeria-concentration (z-listeria / z-area)
      ]
    ]
    ; Nichos Z2 (gomas, juntas, ruedas): HARBORAGE DEBIL. Misma logica que
    ; los nichos Z3 pero con menor probabilidad de supervivencia: se golpean
    ; con prob niche-z2-deep-clean-prob (>0) y sobreviven solo
    ; niche-z2-deep-clean-survival. La fraccion no golpeada persiste.
    ask zones with [ not z-cleanable? and z-category = 2 and z-listeria > 0 ] [
      if random-float 100 < niche-z2-deep-clean-prob [
        set z-listeria (random-binomial z-listeria niche-z2-deep-clean-survival)
        set z-listeria-concentration (z-listeria / z-area)
      ]
    ]
    ; Nichos AMBIENTALES (Z3 no-limpiables): harborage permanente. Solo se
    ; reducen si niche-deep-clean-prob > 0 (palanca de calibracion;
    ; 0 = reservorio puro estilo EnABLe).
    ask zones with [ not z-cleanable? and z-category = 3 and z-listeria > 0 ] [
      if random-float 100 < niche-deep-clean-prob [
        set z-listeria (random-binomial z-listeria niche-deep-clean-survival)
        set z-listeria-concentration (z-listeria / z-area)
      ]
    ]
  ] [
    ask zones with [ z-cleanable? and z-listeria > 0 ] [
      if random-float 100 < prob-cleanable-cln [
        set z-listeria (random-binomial z-listeria all-cln-reduction)
        set z-listeria-concentration (z-listeria / z-area)
      ]
    ]
  ]
  clean-floor
end

; v5.2: limpieza del suelo (planta y mezzanine), como `clean` de Fruit_EnABLe_A.nlogo.
; Suelo de planta (resina epoxi): floor-cln-reduction. Suelo del mezzanine (acero inoxidable):
; all-cln-reduction, la misma reduccion rutinaria que el equipo de acero.
; Siempre con la probabilidad de la limpieza RUTINARIA (prob-cleanable-cln), tambien en dias
; de deep-clean, y con su propia reduccion (floor-cln-reduction, Cai et al. 2020): el suelo
; no recibe el mismo producto ni la misma intensidad que el equipo.
; La junta suelo-pared (p-water = 35) no es limpiable y queda como nicho.
to clean-floor
  ask patches with [ p-listeria > 0 and p-water > 0 and p-water != 35 and p-niche? != true ] [
    if random-float 100 < prob-cleanable-cln [
      set p-listeria (random-binomial p-listeria floor-cln-reduction)
      if p-area > 0 [ set p-listeria-concentration (p-listeria / p-area) ]
    ]
  ]
  ask patches with [ m-height > 0 and m-floor-listeria > 0 ] [
    if random-float 100 < prob-cleanable-cln [
      set m-floor-listeria (random-binomial m-floor-listeria all-cln-reduction)   ; mezzanine de ACERO: reduccion de equipo
      if p-area > 0 [ set m-floor-listeria-concentration (m-floor-listeria / p-area) ]
    ]
  ]
end

to decay-niches
  ask zones with [ not z-cleanable? and z-listeria > 0 ] [
    let survival niche-survival-dry
    if z-water = 2 [ set survival niche-survival-moist ]
    if z-water = 3 [ set survival niche-survival-wet ]
    if z-water = 4 [ set survival niche-survival-moist ]
    set z-listeria (random-binomial z-listeria survival)
    set z-listeria-concentration (z-listeria / z-area)
  ]
end

; ===========================================================
;  MICROBIAL GROWTH (Monod kinetics)
; ===========================================================

to grow
  ; Planta refrigerada 4-8 C en las tres salas (dumping, clean-room,
  ; packaging) -> mu-max-rt aplicable en todas. mu-max-at se mantiene
  ; como variable global por compatibilidad con futuras versiones que
  ; modelen escenarios de rotura de cadena de frio.
  ask zones with [ z-water = 2 or z-water = 3 ] [
    let N z-listeria-concentration
    set z-listeria-concentration ((K * N * e ^ mu-max-rt) / (K + N * ((e ^ mu-max-rt) - 1)))
    if z-listeria-concentration > K [ set z-listeria-concentration K ]
    set z-listeria round (z-listeria-concentration * z-area)
  ]
  ; v5.1 (M5): crecimiento en el SUELO de planta humedo (p-water 2 = humedo,
  ; 3 = agua visible), misma cinetica logistica y misma condicion que el `grow`
  ; de Fruit_EnABLe_A.nlogo (p-water > 1 and p-water <= 3). En v5 el suelo no crecia.
  ask patches with [ p-water > 1 and p-water <= 3 and p-listeria-concentration > 0 ] [
    let Np p-listeria-concentration
    set p-listeria-concentration ((K * Np * e ^ mu-max-rt) / (K + Np * ((e ^ mu-max-rt) - 1)))
    if p-listeria-concentration > K [ set p-listeria-concentration K ]
    if p-area > 0 [ set p-listeria round (p-listeria-concentration * p-area) ]
  ]
  ; Crecimiento en techo humedo (misma cinetica logistica, misma mu-max-rt).
  ; Ref: Fruit_EnABLe_A.nlogo; Sullivan et al. (2021).
  ask patches with [c-water > 1 and c-listeria-concentration > 0] [
    let Nc c-listeria-concentration
    set c-listeria-concentration ((K * Nc * e ^ mu-max-rt) / (K + Nc * ((e ^ mu-max-rt) - 1)))
    if c-listeria-concentration > K [ set c-listeria-concentration K ]
    if p-area > 0 [ set c-listeria round (c-listeria-concentration * p-area) ]
  ]
  ; Crecimiento en suelo de mezzanine humedo.
  ask patches with [m-height > 0 and m-water > 1 and m-floor-listeria-concentration > 0] [
    let Nm m-floor-listeria-concentration
    set m-floor-listeria-concentration ((K * Nm * e ^ mu-max-rt) / (K + Nm * ((e ^ mu-max-rt) - 1)))
    if m-floor-listeria-concentration > K [ set m-floor-listeria-concentration K ]
    if p-area > 0 [ set m-floor-listeria round (m-floor-listeria-concentration * p-area) ]
  ]
end

to update-listeria
  ask zones with [ z-listeria-concentration > K ] [ set z-listeria-concentration K ]
  ask zones with [ z-listeria < 1 and any? listeria-here ] [
    ask listeria-here [ die ]
    set z-listeria 0
    set z-listeria-concentration 0
  ]
  ask zones with [ z-listeria >= 1 ] [
    if count listeria-here > 1 [
      ask listeria-here [ die ]
      hatch-listeria 1 [ listeria-setup setxy xcor ycor ]
    ]
  ]
  ask zones [ zone-recolor ]
end

to dry-water
  ask zones with [ z-water = 4 ] [ set z-water z-default-water ]
  ; Nichos no-limpiables AMBIENTALES (Z3) y NO de contacto (Z2: gomas,
  ; juntas, ruedas) se mantienen humedos para sostener el reservorio:
  ; retienen humedad de forma cronica. z-water=3 -> grow corre cada tick.
  ; El equipo de CONTACTO no-limpiable (Z1: cutter, blades, dryer, tank) NO
  ; recibe este trato: se desmonta y limpia en el deep-clean, por lo que
  ; debe poder secarse y quedar negativo post-limpieza (objetivo Z1 post ~= 0%).
  ; Ref: Carpentier & Cerf (2011); modelo de anidamiento de EnABLe.
  ask zones with [ not z-cleanable? and z-category != 1 ] [ set z-water 3 ]
  ; Secado gradual de techo y mezzanine (-0.2/tick), igual que EnABLe.
  ; Ref: Fruit_EnABLe_A.nlogo (Sullivan et al. 2021).
  ask patches with [c-water > 1] [
    set c-water max (list 1 (c-water - 0.2))
  ]
  ask patches with [m-height > 0 and m-water > 1] [
    set m-water max (list 1 (m-water - 0.2))
  ]
end

; ===========================================================
;  TIME TRACKING
; ===========================================================

to increment-contam-time
  ask zones with [ z-listeria = 0 and z-contam-counter != 0 ] [ set z-contam-counter 0 ]
  ask zones with [ z-listeria > 0 ] [
    set z-time-contaminated (z-time-contaminated + 1)
    set z-contam-counter    (z-contam-counter + 1)
    set z-max-consec-contam  max (list z-contam-counter z-max-consec-contam)
    set z-conc-sum          (z-conc-sum + z-listeria-concentration)  ; para conc media si contaminado
  ]
end

to increment-detectable-time
  ask zones with [ z-listeria-concentration > 0.1  and z-area <= 100 ] [
    set z-time-detect     (z-time-detect + 1)
    set z-prev-counter    (z-prev-counter + 1)
    set z-max-consec-detect max (list z-prev-counter z-max-consec-detect)
  ]
  ask zones with [ z-listeria-concentration > 0.016 and z-area > 100 ] [
    set z-time-detect     (z-time-detect + 1)
    set z-prev-counter    (z-prev-counter + 1)
    set z-max-consec-detect max (list z-prev-counter z-max-consec-detect)
  ]
  ask zones with [ z-listeria-concentration <= 0.1  and z-area <= 100 ] [ set z-prev-counter 0 ]
  ask zones with [ z-listeria-concentration <= 0.016 and z-area > 100 ] [ set z-prev-counter 0 ]
end

; ===========================================================
;  DATA COLLECTION
; ===========================================================

to monitor-all
  ; Prevalencia TOTAL de planta en este snapshot semanal (misma definicion que
  ; final-plant-prevalence: zonas contaminadas / total zonas * 100, con umbral
  ; dual por area). Serie escalar para el analisis de meseta del SA de raw-tc.
  set total-prev-list lput (
    (count zones with [z-listeria-concentration > 0.1  and z-area <= 100] +
     count zones with [z-listeria-concentration > 0.016 and z-area > 100]) /
    max (list 1 count zones) * 100
  ) total-prev-list

  foreach sort-on [ who ] zones [ [z] -> ask z [
    set all-count-list lput z-listeria all-count-list
    set all-prev-list  lput z-prev     all-prev-list
    set all-conc-list  lput z-listeria-concentration all-conc-list
  ]]

  let prev-count-fn [ [loc] ->
    (count zones with [ z-location = loc and z-listeria-concentration > 0.1  and z-area <= 100 ] +
     count zones with [ z-location = loc and z-listeria-concentration > 0.016 and z-area > 100 ])
  ]

  ; dumping-area
  ask zones with [ z-location = "dumping-area" ] [
    set dumping-all-conc-list  lput z-listeria-concentration dumping-all-conc-list
    set dumping-all-count-list lput z-listeria dumping-all-count-list
  ]
  let dn count zones with [ z-location = "dumping-area" ]
  if dn > 0 [
    set dumping-all-prev  ((runresult prev-count-fn "dumping-area") / dn * 100)
    set dumping-all-prev-list lput dumping-all-prev dumping-all-prev-list
  ]

  ; clean-room
  ask zones with [ z-location = "clean-room" ] [
    set cleanroom-all-conc-list  lput z-listeria-concentration cleanroom-all-conc-list
    set cleanroom-all-count-list lput z-listeria cleanroom-all-count-list
  ]
  let cn count zones with [ z-location = "clean-room" ]
  if cn > 0 [
    set cleanroom-all-prev  ((runresult prev-count-fn "clean-room") / cn * 100)
    set cleanroom-all-prev-list lput cleanroom-all-prev cleanroom-all-prev-list
  ]

  ; packaging-area
  ask zones with [ z-location = "packaging-area" ] [
    set packaging-all-conc-list  lput z-listeria-concentration packaging-all-conc-list
    set packaging-all-count-list lput z-listeria packaging-all-count-list
  ]
  let pn count zones with [ z-location = "packaging-area" ]
  if pn > 0 [
    set packaging-all-prev  ((runresult prev-count-fn "packaging-area") / pn * 100)
    set packaging-all-prev-list lput packaging-all-prev packaging-all-prev-list
  ]

  ; hygienic zone categories
  let z1n count zones with [ z-category = 1 ]
  if z1n > 0 [
    ask zones with [ z-category = 1 ] [
      set z1-all-conc-list  lput z-listeria-concentration z1-all-conc-list
      set z1-all-count-list lput z-listeria z1-all-count-list
    ]
    set z1-all-prev ((count zones with [z-category = 1 and z-listeria-concentration > 0.1  and z-area <= 100] +
                      count zones with [z-category = 1 and z-listeria-concentration > 0.016 and z-area > 100]) / z1n * 100)
    set z1-all-prev-list lput z1-all-prev z1-all-prev-list
  ]
  let z2n count zones with [ z-category = 2 ]
  if z2n > 0 [
    ask zones with [ z-category = 2 ] [
      set z2-all-conc-list  lput z-listeria-concentration z2-all-conc-list
      set z2-all-count-list lput z-listeria z2-all-count-list
    ]
    set z2-all-prev ((count zones with [z-category = 2 and z-listeria-concentration > 0.1  and z-area <= 100] +
                      count zones with [z-category = 2 and z-listeria-concentration > 0.016 and z-area > 100]) / z2n * 100)
    set z2-all-prev-list lput z2-all-prev z2-all-prev-list
  ]
  let z3n count zones with [ z-category = 3 ]
  if z3n > 0 [
    ask zones with [ z-category = 3 ] [
      set z3-all-conc-list  lput z-listeria-concentration z3-all-conc-list
      set z3-all-count-list lput z-listeria z3-all-count-list
    ]
    set z3-all-prev ((count zones with [z-category = 3 and z-listeria-concentration > 0.1  and z-area <= 100] +
                      count zones with [z-category = 3 and z-listeria-concentration > 0.016 and z-area > 100]) / z3n * 100)
    set z3-all-prev-list lput z3-all-prev z3-all-prev-list
  ]
end

to monitor-turtles
  let bn count zones with [ z-item-name = "belt" ]
  if bn > 0 [
    set belt-prev ((count zones with [z-item-name = "belt" and z-listeria-concentration > 0.1  and z-area <= 100] +
                    count zones with [z-item-name = "belt" and z-listeria-concentration > 0.016 and z-area > 100]) / bn * 100)
    set belt-prev-list  lput belt-prev belt-prev-list
    set belt-count-list lput (count zones with [z-item-name = "belt" and z-listeria > 0]) belt-count-list
  ]
  let drn count zones with [ z-item-name = "drain" or z-item-name = "drain-long" ]
  if drn > 0 [
    set drain-prev ((count zones with [(z-item-name = "drain" or z-item-name = "drain-long") and z-listeria-concentration > 0.1  and z-area <= 100] +
                     count zones with [(z-item-name = "drain" or z-item-name = "drain-long") and z-listeria-concentration > 0.016 and z-area > 100]) / drn * 100)
    set drain-prev-list  lput drain-prev drain-prev-list
    set drain-count-list lput (count zones with [(z-item-name = "drain" or z-item-name = "drain-long") and z-listeria > 0]) drain-count-list
  ]
  let en count zones with [ z-item-name = "employee" ]
  if en > 0 [
    set employee-prev ((count zones with [z-item-name = "employee" and z-listeria-concentration > 0.1  and z-area <= 100] +
                        count zones with [z-item-name = "employee" and z-listeria-concentration > 0.016 and z-area > 100]) / en * 100)
    set employee-prev-list  lput employee-prev employee-prev-list
    set employee-count-list lput (count zones with [z-item-name = "employee" and z-listeria > 0]) employee-count-list
  ]
  let tn count zones with [ z-item-name = "tank" ]
  if tn > 0 [
    set tank-prev ((count zones with [z-item-name = "tank" and z-listeria-concentration > 0.1  and z-area <= 100] +
                    count zones with [z-item-name = "tank" and z-listeria-concentration > 0.016 and z-area > 100]) / tn * 100)
    set tank-prev-list  lput tank-prev tank-prev-list
    set tank-count-list lput (count zones with [z-item-name = "tank" and z-listeria > 0]) tank-count-list
  ]
end

to monitor-time
  foreach sort-on [ who ] zones [ [z] -> ask z [
    set all-time-contaminated-list  lput z-time-contaminated   all-time-contaminated-list
    set all-max-consec-contam-list  lput z-max-consec-contam   all-max-consec-contam-list
    set all-time-detect-list        lput z-time-detect         all-time-detect-list
    set all-max-consec-detect-list  lput z-max-consec-detect   all-max-consec-detect-list
    set all-contacts-list           lput z-contacts            all-contacts-list
    set all-transfers-list          lput z-transfers           all-transfers-list
    set all-maintenance-events-list lput z-maintenance         all-maintenance-events-list
  ]]
end

; ===========================================================
;  SIMULATION REPORT EXPORT
; ===========================================================

to export-report
  let fname (word "report_seed" local-seed "_tick" ticks ".txt")
  carefully [ file-delete fname ] []
  file-open fname

  file-print "============================================================"
  file-print "  SIMULATION REPORT - Listeria Fresh Food ABM"
  file-print "============================================================"
  file-print (word "Seed              : " local-seed)
  file-print (word "Total ticks       : " ticks " (" time-of-simulation " weeks x 168 h)")
  file-print (word "Total zones       : " count zones)
  file-print (word "Directed links    : " count contact-links)
  file-print (word "Proximity links   : " count proximity-links)
  file-print ""

  ; --- Plant-level prevalence ---
  file-print "--- PLANT-LEVEL PREVALENCE ---"
  file-print (word "Initial  (tick 0)   : " precision initial-plant-prevalence 2 " %")
  file-print (word "Final    (tick 2016) : " precision final-plant-prevalence   2 " %")
  ifelse length all-prev-list > 0
    [ file-print (word "Mean over sim (all snapshots): " precision (mean all-prev-list * 100) 2 " %") ]
    [ file-print "Mean over sim: no data collected" ]
  file-print ""

  ; --- Prevalencia por area ---
  file-print (word "--- PREVALENCE BY AREA (%) [" time-of-simulation " weekly snapshots @ Mon h=9] ---")
  ifelse length dumping-all-prev-list > 0 [
    file-print (word "Dumping area  snapshots: " map [ x -> precision x 1 ] dumping-all-prev-list)
    file-print (word "Dumping area  mean     : " precision mean dumping-all-prev-list 2 " %")
  ] [ file-print "Dumping area: no data" ]
  ifelse length cleanroom-all-prev-list > 0 [
    file-print (word "Clean room    snapshots: " map [ x -> precision x 1 ] cleanroom-all-prev-list)
    file-print (word "Clean room    mean     : " precision mean cleanroom-all-prev-list 2 " %")
  ] [ file-print "Clean room: no data" ]
  ifelse length packaging-all-prev-list > 0 [
    file-print (word "Packaging     snapshots: " map [ x -> precision x 1 ] packaging-all-prev-list)
    file-print (word "Packaging     mean     : " precision mean packaging-all-prev-list 2 " %")
  ] [ file-print "Packaging: no data" ]
  file-print ""

  ; --- Prevalencia por zona higienica ---
  file-print "--- PREVALENCE BY HYGIENE ZONE CATEGORY (%) ---"
  ifelse length z1-all-prev-list > 0
    [ file-print (word "Zone 1 (food-contact)     mean=" precision mean z1-all-prev-list 2 "  snapshots=" map [ x -> precision x 1 ] z1-all-prev-list) ]
    [ file-print "Zone 1: no data" ]
  ifelse length z2-all-prev-list > 0
    [ file-print (word "Zone 2 (non-food-contact) mean=" precision mean z2-all-prev-list 2 "  snapshots=" map [ x -> precision x 1 ] z2-all-prev-list) ]
    [ file-print "Zone 2: no data" ]
  ifelse length z3-all-prev-list > 0
    [ file-print (word "Zone 3 (environmental)    mean=" precision mean z3-all-prev-list 2 "  snapshots=" map [ x -> precision x 1 ] z3-all-prev-list) ]
    [ file-print "Zone 3: no data" ]
  file-print ""

  ; --- Prevalencia por tipo de agente ---
  file-print "--- PREVALENCE BY AGENT TYPE (%) ---"
  ifelse length belt-prev-list > 0
    [ file-print (word "Belt     mean=" precision mean belt-prev-list     2 "  snapshots=" map [ x -> precision x 1 ] belt-prev-list) ]
    [ file-print "Belt: no data" ]
  ifelse length drain-prev-list > 0
    [ file-print (word "Drain    mean=" precision mean drain-prev-list    2 "  snapshots=" map [ x -> precision x 1 ] drain-prev-list) ]
    [ file-print "Drain: no data" ]
  ifelse length employee-prev-list > 0
    [ file-print (word "Employee mean=" precision mean employee-prev-list 2 "  snapshots=" map [ x -> precision x 1 ] employee-prev-list) ]
    [ file-print "Employee: no data" ]
  ifelse length tank-prev-list > 0
    [ file-print (word "Tank     mean=" precision mean tank-prev-list     2 "  snapshots=" map [ x -> precision x 1 ] tank-prev-list) ]
    [ file-print "Tank: no data" ]
  file-print ""

  ; --- Limpieza profunda del viernes: antes y despues ---
  file-print "--- FRIDAY DEEP-CLEAN: PREVALENCE BEFORE vs AFTER (%) ---"
  ifelse length friday-prev-before-clean = length friday-prev-after-clean and length friday-prev-before-clean > 0 [
    file-print "Week | Before (%) | After (%) | Reduction (pp)"
    file-print "-----+------------+-----------+---------------"
    (foreach friday-prev-before-clean friday-prev-after-clean [ [b a] ->
      let wk    item 0 b
      let prev-b precision (item 1 b) 2
      let prev-a precision (item 1 a) 2
      let reduction precision ((item 1 b) - (item 1 a)) 2
      file-print (word "  " wk "  | " prev-b "       | " prev-a "      | " reduction)
    ])
  ] [
    file-print (word "(no data — simulation may not have completed all " time-of-simulation " weeks)")
  ]
  file-print ""

  ; --- Events ---
  file-print "--- CONTAMINATION EVENTS ---"
  file-print (word "Raw material introductions : " introduction-raw)
  file-print (word "Maintenance events         : " maintenance-event)
  file-print (word "Zone-to-zone transfers     : " zone-to-zone)
  file-print (word "Condensation drip events   : " condensation-drip)
  let n-mezz-patches count patches with [m-height > 0]
  file-print (word "Mezzanine footprint patches: " n-mezz-patches)
  file-print (word "p-condensation (this run)  : " precision p-condensation 4)
  file-print (word "Patch-to-patch transfers   : " patch-to-patch)
  file-print (word "p-patch-spread (this run)  : " precision p-patch-spread 4)
  file-print (word "p-water-spread (this run)  : " precision p-water-spread 4)
  file-print (word "spread-tc      (this run)  : " precision spread-tc 4 " %")
  file-print (word "Zone-to-floor drop events  : " zone-to-floor-events)
  file-print (word "p-food-dropped (this run)  : " precision p-food-dropped 2 " %")
  file-print ""

  ; --- Sampling submodel (validation vs data_real_sampling.xlsx) ---
  file-print "--- SAMPLING SUBMODEL ---"
  file-print (word "Total sampling events      : " sample-event-count)
  file-print (word "Sampling day               : " sample-day " (day " sample-day-num ")")
  file-print (word "samples-per-event          : " samples-per-event)
  file-print (word "pre-clean sampling enabled : " sample-pre-clean?)
  file-print (word "post-clean sampling enabled: " sample-post-clean?)
  file-print (word "Total records emitted      : " length sample-records)
  file-print ""
  file-print "Prevalencia detectada por zona × estado limpieza (positivos/total = %):"
  (foreach
    (list "Z1 pre" "Z2 pre" "Z3 pre" "Z1 post" "Z2 post" "Z3 post")
    (list sample-pos-z1-pre sample-pos-z2-pre sample-pos-z3-pre
          sample-pos-z1-post sample-pos-z2-post sample-pos-z3-post)
    (list sample-n-z1-pre sample-n-z2-pre sample-n-z3-pre
          sample-n-z1-post sample-n-z2-post sample-n-z3-post)
    [ [lbl pos n] ->
      let pct ifelse-value (n > 0) [ precision (pos / n * 100) 2 ] [ "n/a" ]
      file-print (word "  " lbl " : " pos "/" n " (" pct " %)")
    ])
  file-print ""
  file-print "Prevalencia detectada por area (positivos/total = %):"
  (foreach
    (list "dumping-area" "clean-room" "packaging-area")
    (list sample-pos-dump sample-pos-clean sample-pos-pack)
    (list sample-n-dump sample-n-clean sample-n-pack)
    [ [lbl pos n] ->
      let pct ifelse-value (n > 0) [ precision (pos / n * 100) 2 ] [ "n/a" ]
      file-print (word "  " lbl " : " pos "/" n " (" pct " %)")
    ])
  file-print ""

  ; --- Contamination time stats ---
  file-print "--- CONTAMINATION TIME STATS (mean per zone, hrs) ---"
  ifelse length all-time-contaminated-list > 0 [
    file-print (word "Mean time contaminated       : " precision mean all-time-contaminated-list  1 " h")
    file-print (word "Mean max consec. contam.     : " precision mean all-max-consec-contam-list  1 " h")
    file-print (word "Mean time detectable         : " precision mean all-time-detect-list        1 " h")
    file-print (word "Mean max consec. detectable  : " precision mean all-max-consec-detect-list  1 " h")
  ] [ file-print (word "Time stats: not yet collected (collected at tick " ((time-of-simulation * 168) - 2) ")") ]
  file-print ""

  ; --- Top 10 most contaminated zones ---
  file-print "--- TOP 10 ZONES BY TIME CONTAMINATED ---"
  let ranked sort-on [ (- z-time-contaminated) ] zones
  let n-show min (list 10 length ranked)
  foreach sublist ranked 0 n-show [ [z] ->
    ask z [
      file-print (word
        "who=" who
        "  name=" z-item-name
        "  location=" z-location
        "  category=" z-category
        "  t-contam=" z-time-contaminated "h"
        "  max-consec=" z-max-consec-contam "h"
        "  t-detect=" z-time-detect "h"
        "  cleanable=" z-cleanable?
      )
    ]
  ]
  file-print ""

  ; --- Zones never contaminated ---
  let never-contam count zones with [ z-time-contaminated = 0 ]
  file-print (word "Zones never contaminated: " never-contam " / " count zones
    " (" precision (never-contam / max (list 1 count zones) * 100) 1 " %)")

  ; --- Zonas no limpiables que se contaminaron ---
  let niche-zones zones with [ not z-cleanable? and z-time-contaminated > 0 ]
  file-print (word "Non-cleanable zones ever contaminated (potential niches): " count niche-zones)
  if any? niche-zones [
    ask niche-zones [
      file-print (word "  who=" who " name=" z-item-name " loc=" z-location " t-contam=" z-time-contaminated "h")
    ]
  ]
  file-print ""

  file-print "============================================================"
  file-close
  output-print (word ">>> Report saved: " fname)
end

; ===========================================================
;  SUBMODELO DE MUESTREO
; ===========================================================
; Portado del procedimiento `sample` de Fruit_EnABLe_A.nlogo (CPS 2019).
; Objetivo: producir registros directamente comparables con el dataset
; real `data_real_sampling.xlsx`, columnas:
;   product_type | sampling_date | sampling_number |
;   processing_sampling_zone | cleaning_disinfection |
;   processing_sampling_room | sampling_point_number |
;   sampling_point | lm_detection | lm_strain
;
; Detección con tasas de falso negativo segun concentracion (EnABLe):
;   conc en (0, 10]   CFU/cm²  -> FN = 10 %
;   conc en (10, 100] CFU/cm²  -> FN = 1 %
;   conc >  100       CFU/cm²  -> FN = 0 %
;   conc = 0                   -> resultado = 0 (no detectado)
; v5.1 (M7): antes de aplicar el falso negativo, la concentracion debe superar
; el umbral de deteccion (0.1 CFU/cm2 si area <= 100 cm2; 0.016 si > 100 cm2).
;
; Disparo: dia configurable via chooser `sample-day` (default Friday).
;   - pre-clean : hora 15 (fin de produccion, antes del turno de limpieza)
;   - post-clean: hora 22 (tras completar el deep-clean de h20-21)
; Ambos eventos son opt-in via switches `sample-pre-clean?` y
; `sample-post-clean?`.
;
; Ref: Sullivan G., Wiedmann M. (2021); Fruit_EnABLe_A.nlogo.

to-report day-name-to-num [ name ]
  if name = "Monday"    [ report 1 ]
  if name = "Tuesday"   [ report 2 ]
  if name = "Wednesday" [ report 3 ]
  if name = "Thursday"  [ report 4 ]
  if name = "Friday"    [ report 5 ]
  if name = "Saturday"  [ report 6 ]
  if name = "Sunday"    [ report 7 ]
  report 5
end

to-report room-code-for [ loc ]
  ; Mapeo dumping/clean/packaging -> codigos del dataset real (11/25/73).
  ; Ajustar si el maestro de codigos cambia.
  if loc = "dumping-area"   [ report 11 ]
  if loc = "clean-room"     [ report 25 ]
  if loc = "packaging-area" [ report 73 ]
  report 0
end

; v5.1 (M7): umbral de deteccion por area, el mismo que usan las prevalencias
; del modelo: 0.1 CFU/cm2 si area <= 100 cm2 y 0.016 CFU/cm2 si area > 100 cm2.
to-report detect-threshold [ area ]
  report ifelse-value (area <= 100) [ 0.1 ] [ 0.016 ]
end

to-report sample-detect [ conc area ]
  ; Devuelve 1 si la muestra es positiva, 0 si negativa (incluye falso neg.).
  ; v5.1 (M7): por debajo del umbral de deteccion el resultado es negativo.
  ; Por encima se aplican las tasas de falso negativo de EnABLe.
  if conc <= detect-threshold area [ report 0 ]
  if conc <= 10 [
    ifelse random-float 100 < 10 [ report 0 ] [ report 1 ]  ; FN 10 %
  ]
  if conc <= 100 [
    ifelse random-float 100 < 1 [ report 0 ] [ report 1 ]   ; FN 1 %
  ]
  report 1                                                  ; FN 0 %
end

to record-sample-for-zone [ cleaning-state point-no point-name ]
  set z-sampled? true
  let result sample-detect z-listeria-concentration z-area

  ; Acumulador por categoria × cleaning-state
  ifelse cleaning-state = 0 [
    if z-category = 1 [
      set sample-n-z1-pre (sample-n-z1-pre + 1)
      if result = 1 [ set sample-pos-z1-pre (sample-pos-z1-pre + 1) ]
    ]
    if z-category = 2 [
      set sample-n-z2-pre (sample-n-z2-pre + 1)
      if result = 1 [ set sample-pos-z2-pre (sample-pos-z2-pre + 1) ]
    ]
    if z-category = 3 [
      set sample-n-z3-pre (sample-n-z3-pre + 1)
      if result = 1 [ set sample-pos-z3-pre (sample-pos-z3-pre + 1) ]
    ]
  ] [
    if z-category = 1 [
      set sample-n-z1-post (sample-n-z1-post + 1)
      if result = 1 [ set sample-pos-z1-post (sample-pos-z1-post + 1) ]
    ]
    if z-category = 2 [
      set sample-n-z2-post (sample-n-z2-post + 1)
      if result = 1 [ set sample-pos-z2-post (sample-pos-z2-post + 1) ]
    ]
    if z-category = 3 [
      set sample-n-z3-post (sample-n-z3-post + 1)
      if result = 1 [ set sample-pos-z3-post (sample-pos-z3-post + 1) ]
    ]
  ]

  ; Acumulador por area
  if z-location = "dumping-area" [
    set sample-n-dump (sample-n-dump + 1)
    if result = 1 [ set sample-pos-dump (sample-pos-dump + 1) ]
  ]
  if z-location = "clean-room" [
    set sample-n-clean (sample-n-clean + 1)
    if result = 1 [ set sample-pos-clean (sample-pos-clean + 1) ]
  ]
  if z-location = "packaging-area" [
    set sample-n-pack (sample-n-pack + 1)
    if result = 1 [ set sample-pos-pack (sample-pos-pack + 1) ]
  ]

  ; Registro CSV alineado con data_real_sampling_cut-fruits.xlsx.
  ; `point-no` y `point-name` proceden del punto real hisopado.
  set sample-records lput
    (list 10 ticks sample-event-count z-category cleaning-state
          (room-code-for z-location) point-no point-name result 0)
    sample-records
end

to sample [ cleaning-state ]
  ; Reproduce el muestreo real: usa los agentes asignados en
  ; real_sampling_plan.txt para el estado pre/post limpieza correspondiente.
  ; Si falta el plan, conserva el muestreo aleatorio anterior como respaldo.
  set sample-event-count (sample-event-count + 1)

  ; Resetear flag z-sampled? al inicio del evento
  ask zones [ set z-sampled? false ]

  let plan-rows filter [ row -> item 0 row = cleaning-state ] real-sampling-plan

  ifelse length plan-rows > 0 [
    foreach plan-rows [ row ->
      let point-no item 1 row
      let point-name item 2 row
      let target-who item 3 row
      let target one-of zones with [ who = target-who ]
      ifelse target != nobody [
        ask target [ record-sample-for-zone cleaning-state point-no point-name ]
      ] [
        output-print (word "WARNING: sampling target who=" target-who " not found for point " point-no " (" point-name ")")
      ]
    ]
  ] [
    ; Respaldo legacy: muestra aleatoria de superficies/equipos.
    let universe zones with [ z-item-name != "employee" ]
    let n-target min (list samples-per-event count universe)
    if n-target > 0 [
      ask n-of n-target universe [
        record-sample-for-zone cleaning-state who z-item-name
      ]
    ]
  ]
end

to export-sampling-csv
  if length sample-records = 0 [ stop ]
  let fname (word "sampling_seed" local-seed "_v5.csv")
  carefully [ file-delete fname ] []
  file-open fname
  file-print "product_type,sampling_date,sampling_number,processing_sampling_zone,cleaning_disinfection,processing_sampling_room,sampling_point_number,sampling_point,lm_detection,lm_strain"
  foreach sample-records [ rec ->
    file-print (word
      item 0 rec "," item 1 rec "," item 2 rec "," item 3 rec ","
      item 4 rec "," item 5 rec "," item 6 rec "," item 7 rec ","
      item 8 rec "," item 9 rec)
  ]
  file-close
  output-print (word ">>> Sampling CSV exported: " fname)
end

; ===========================================================
;  VALIDACION ESTILO SULLIVAN et al. (2021)
; ===========================================================
; Muestreo in silico fiel al plan real: cada fila del plan enriquecido
; hisopa el agente mapeado en su estado de limpieza. La deteccion usa el
; mismo modelo de falso-negativo (sample-detect). La prevalencia se agrega
; por celda zona_real x limpieza, SOLO en la ventana post-burn-in
; (week > val-burnin-weeks), pooled sobre todas las semanas de la ventana.
; Cada semana se registra ademas en val-weekly-records para diagnosticar
; el burn-in (curva prevalencia-vs-semana hasta meseta).

; Campana activa (1/2/3) segun la semana: reproduce los 3 muestreos reales en
; 3 semanas distintas de la meseta (ultimas 3 semanas del horizonte). Fuera de
; esas semanas devuelve 0 (no se muestrea). Todas > val-burnin-weeks (= T-4).
to-report active-campaign
  if week = (time-of-simulation - 2) [ report 1 ]
  if week = (time-of-simulation - 1) [ report 2 ]
  if week = time-of-simulation       [ report 3 ]
  report 0
end

to validation-sample [ cstate ]
  let camp active-campaign
  if camp = 0 [ stop ]
  ; Filtra las filas del plan de ESTA campana y ESTE estado de limpieza.
  let plan-rows filter [ row -> (item 0 row = camp) and (item 1 row = cstate) ] val-plan
  foreach plan-rows [ row ->
    let rzone  item 2 row
    let who-id item 3 row
    let target one-of zones with [ who = who-id ]
    if target != nobody [
      let result sample-detect ([ z-listeria-concentration ] of target) ([ z-area ] of target)
      set val-weekly-records lput (list week rzone cstate who-id result) val-weekly-records
      val-accumulate rzone cstate result                       ; pooled (3 campanas)
      val-camp-accumulate camp rzone cstate result             ; por campana
      val-cat-accumulate ([z-item-name] of target) result camp ; por categoria (pooled + campana)
    ]
  ]
end

; Muestreo de PARCHES DE SUELO por COORDENADA (estilo Sullivan et al. 2021,
; possible-z-patches). Lee validation_floor_plan.txt: cada fila indica el parche
; (pxcor, pycor) que representa un punto de muestreo de suelo real, su zona y estado
; de limpieza. Se hisopa la capa de suelo (p-listeria-concentration) del parche con
; el mismo modelo de falso-negativo. Sustituye al proxy anterior via drenajes.
to validation-floor-sample [ cstate ]
  let camp active-campaign
  if camp = 0 [ stop ]
  let plan-rows filter [ row -> (item 0 row = camp) and (item 1 row = cstate) ] val-floor-plan
  foreach plan-rows [ row ->
    let rzone item 2 row
    let px    item 3 row
    let py    item 4 row
    if (px >= min-pxcor and px <= max-pxcor and py >= min-pycor and py <= max-pycor) [
      let target patch px py
      if target != nobody [
        ; Rama mezzanine (fiel a Sullivan): si el parche esta bajo una entreplanta
        ; (m-height > 0) se hisopa la capa de suelo del mezzanine; si no, el suelo base.
        let conc [ p-listeria-concentration ] of target
        if [ m-height ] of target > 0 [ set conc [ m-floor-listeria-concentration ] of target ]
        let fresult sample-detect conc ([ p-area ] of target)
        val-floor-accumulate rzone cstate fresult              ; pooled (3 campanas)
        val-flcamp-accumulate camp rzone cstate fresult        ; por campana
      ]
    ]
  ]
end

; Acumula el resultado del muestreo por CATEGORIA de equipo (z-item-name).
; Pooled sobre las 3 campanas (como drain-prev/floors-prev de Sullivan) Y por campana.
to val-cat-accumulate [ catname result camp ]
  let ci position catname val-cat-names
  if ci != false [
    ; pooled
    set val-cat-n replace-item ci val-cat-n ((item ci val-cat-n) + 1)
    if result = 1 [ set val-cat-pos replace-item ci val-cat-pos ((item ci val-cat-pos) + 1) ]
    ; por campana (camp = 1/2/3)
    let kc (camp - 1)
    let rn item kc val-cat-camp-n
    set val-cat-camp-n replace-item kc val-cat-camp-n (replace-item ci rn ((item ci rn) + 1))
    if result = 1 [
      let rpos item kc val-cat-camp-pos
      set val-cat-camp-pos replace-item kc val-cat-camp-pos (replace-item ci rpos ((item ci rpos) + 1))
    ]
  ]
end

; --- Acumuladores por CAMPANA para celdas zona_real x limpieza ---
; Indice de celda ci = (zcat - 1) + (cstate * 3): z1pre=0 z2pre=1 z3pre=2 z1post=3 z2post=4 z3post=5.
to val-camp-accumulate [ camp rzone cstate result ]
  let ci (rzone - 1 + cstate * 3)
  let kc (camp - 1)
  let rn item kc val-camp-cell-n
  set val-camp-cell-n replace-item kc val-camp-cell-n (replace-item ci rn ((item ci rn) + 1))
  if result = 1 [
    let rpos item kc val-camp-cell-pos
    set val-camp-cell-pos replace-item kc val-camp-cell-pos (replace-item ci rpos ((item ci rpos) + 1))
  ]
end

to val-flcamp-accumulate [ camp rzone cstate result ]
  let ci (rzone - 1 + cstate * 3)
  let kc (camp - 1)
  let rn item kc val-flcamp-cell-n
  set val-flcamp-cell-n replace-item kc val-flcamp-cell-n (replace-item ci rn ((item ci rn) + 1))
  if result = 1 [
    let rpos item kc val-flcamp-cell-pos
    set val-flcamp-cell-pos replace-item kc val-flcamp-cell-pos (replace-item ci rpos ((item ci rpos) + 1))
  ]
end

; --- Reporters por CAMPANA (para BehaviorSpace) ---
; Contadores por categoria de la campana camp (listas paralelas a val-cat-names).
to-report val-cat-n-camp   [ camp ] report item (camp - 1) val-cat-camp-n   end
to-report val-cat-pos-camp [ camp ] report item (camp - 1) val-cat-camp-pos end
; Contadores/prevalencia por celda zona_real x limpieza de la campana camp.
to-report val-camp-n   [ camp zcat cstate ] report item (zcat - 1 + cstate * 3) (item (camp - 1) val-camp-cell-n)   end
to-report val-camp-pos [ camp zcat cstate ] report item (zcat - 1 + cstate * 3) (item (camp - 1) val-camp-cell-pos) end
to-report val-camp-prev [ camp zcat cstate ]
  let n (val-camp-n camp zcat cstate)
  if n = 0 [ report 0 ]
  report 100 * (val-camp-pos camp zcat cstate) / n
end
; Idem para el muestreo de PARCHES DE SUELO por campana.
to-report val-flcamp-n   [ camp zcat cstate ] report item (zcat - 1 + cstate * 3) (item (camp - 1) val-flcamp-cell-n)   end
to-report val-flcamp-pos [ camp zcat cstate ] report item (zcat - 1 + cstate * 3) (item (camp - 1) val-flcamp-cell-pos) end

; Prevalencia (%) muestreada de una categoria concreta (para uso interactivo).
to-report val-cat-prev [ catname ]
  let ci position catname val-cat-names
  if ci = false [ report 0 ]
  let n item ci val-cat-n
  if n = 0 [ report 0 ]
  report 100 * (item ci val-cat-pos) / n
end

; Acumula el resultado del muestreo de PARCHE DE SUELO por celda zona x limpieza.
to val-floor-accumulate [ rzone cstate result ]
  if cstate = 0 [
    if rzone = 1 [ set val-fl-n-z1-pre (val-fl-n-z1-pre + 1)   if result = 1 [ set val-fl-pos-z1-pre (val-fl-pos-z1-pre + 1) ] ]
    if rzone = 2 [ set val-fl-n-z2-pre (val-fl-n-z2-pre + 1)   if result = 1 [ set val-fl-pos-z2-pre (val-fl-pos-z2-pre + 1) ] ]
    if rzone = 3 [ set val-fl-n-z3-pre (val-fl-n-z3-pre + 1)   if result = 1 [ set val-fl-pos-z3-pre (val-fl-pos-z3-pre + 1) ] ]
  ]
  if cstate = 1 [
    if rzone = 1 [ set val-fl-n-z1-post (val-fl-n-z1-post + 1) if result = 1 [ set val-fl-pos-z1-post (val-fl-pos-z1-post + 1) ] ]
    if rzone = 2 [ set val-fl-n-z2-post (val-fl-n-z2-post + 1) if result = 1 [ set val-fl-pos-z2-post (val-fl-pos-z2-post + 1) ] ]
    if rzone = 3 [ set val-fl-n-z3-post (val-fl-n-z3-post + 1) if result = 1 [ set val-fl-pos-z3-post (val-fl-pos-z3-post + 1) ] ]
  ]
end

to val-accumulate [ rzone cstate result ]
  if cstate = 0 [
    if rzone = 1 [ set val-n-z1-pre (val-n-z1-pre + 1)   if result = 1 [ set val-pos-z1-pre (val-pos-z1-pre + 1) ] ]
    if rzone = 2 [ set val-n-z2-pre (val-n-z2-pre + 1)   if result = 1 [ set val-pos-z2-pre (val-pos-z2-pre + 1) ] ]
    if rzone = 3 [ set val-n-z3-pre (val-n-z3-pre + 1)   if result = 1 [ set val-pos-z3-pre (val-pos-z3-pre + 1) ] ]
  ]
  if cstate = 1 [
    if rzone = 1 [ set val-n-z1-post (val-n-z1-post + 1) if result = 1 [ set val-pos-z1-post (val-pos-z1-post + 1) ] ]
    if rzone = 2 [ set val-n-z2-post (val-n-z2-post + 1) if result = 1 [ set val-pos-z2-post (val-pos-z2-post + 1) ] ]
    if rzone = 3 [ set val-n-z3-post (val-n-z3-post + 1) if result = 1 [ set val-pos-z3-post (val-pos-z3-post + 1) ] ]
  ]
end

to-report val-n [ zcat cstate ]
  if cstate = 0 [
    if zcat = 1 [ report val-n-z1-pre ]
    if zcat = 2 [ report val-n-z2-pre ]
    if zcat = 3 [ report val-n-z3-pre ]
  ]
  if cstate = 1 [
    if zcat = 1 [ report val-n-z1-post ]
    if zcat = 2 [ report val-n-z2-post ]
    if zcat = 3 [ report val-n-z3-post ]
  ]
  report 0
end

to-report val-pos [ zcat cstate ]
  if cstate = 0 [
    if zcat = 1 [ report val-pos-z1-pre ]
    if zcat = 2 [ report val-pos-z2-pre ]
    if zcat = 3 [ report val-pos-z3-pre ]
  ]
  if cstate = 1 [
    if zcat = 1 [ report val-pos-z1-post ]
    if zcat = 2 [ report val-pos-z2-post ]
    if zcat = 3 [ report val-pos-z3-post ]
  ]
  report 0
end

; Prevalencia (%) por celda zona_real x limpieza, pooled sobre la ventana.
to-report val-prev [ zcat cstate ]
  let n (val-n zcat cstate)
  if n = 0 [ report 0 ]
  report 100 * (val-pos zcat cstate) / n
end

; Prevalencia global (%) sobre todos los sitios muestreados en la ventana.
to-report val-prev-overall
  let ntot   (val-n 1 0) + (val-n 2 0) + (val-n 3 0) + (val-n 1 1) + (val-n 2 1) + (val-n 3 1)
  if ntot = 0 [ report 0 ]
  let postot (val-pos 1 0) + (val-pos 2 0) + (val-pos 3 0) + (val-pos 1 1) + (val-pos 2 1) + (val-pos 3 1)
  report 100 * postot / ntot
end

; --- Reporters del muestreo de PARCHES DE SUELO (Sullivan) ---
to-report val-floor-n [ zcat cstate ]
  if cstate = 0 [
    if zcat = 1 [ report val-fl-n-z1-pre ]
    if zcat = 2 [ report val-fl-n-z2-pre ]
    if zcat = 3 [ report val-fl-n-z3-pre ]
  ]
  if zcat = 1 [ report val-fl-n-z1-post ]
  if zcat = 2 [ report val-fl-n-z2-post ]
  report val-fl-n-z3-post
end
to-report val-floor-pos [ zcat cstate ]
  if cstate = 0 [
    if zcat = 1 [ report val-fl-pos-z1-pre ]
    if zcat = 2 [ report val-fl-pos-z2-pre ]
    if zcat = 3 [ report val-fl-pos-z3-pre ]
  ]
  if zcat = 1 [ report val-fl-pos-z1-post ]
  if zcat = 2 [ report val-fl-pos-z2-post ]
  report val-fl-pos-z3-post
end
to-report val-floor-prev [ zcat cstate ]
  let n (val-floor-n zcat cstate)
  if n = 0 [ report 0 ]
  report 100 * (val-floor-pos zcat cstate) / n
end
to-report val-floor-prev-overall
  let ntot   (val-floor-n 1 0) + (val-floor-n 2 0) + (val-floor-n 3 0) + (val-floor-n 1 1) + (val-floor-n 2 1) + (val-floor-n 3 1)
  if ntot = 0 [ report 0 ]
  let postot (val-floor-pos 1 0) + (val-floor-pos 2 0) + (val-floor-pos 3 0) + (val-floor-pos 1 1) + (val-floor-pos 2 1) + (val-floor-pos 3 1)
  report 100 * postot / ntot
end

; Exporta los registros semanales (solo en corridas de diagnostico de meseta,
; horizonte >= 8 semanas) para la justificacion del burn-in.
to export-validation-weekly-csv
  if not validation-sampling? [ stop ]
  if time-of-simulation < 8 [ stop ]
  if length val-weekly-records = 0 [ stop ]
  let fname (word "validation_weekly_seed" local-seed "_v5.csv")
  carefully [ file-delete fname ] []
  file-open fname
  file-print "seed,week,real_zone,cleaning_state,agent_who,lm_detection"
  foreach val-weekly-records [ rec ->
    file-print (word local-seed "," item 0 rec "," item 1 rec "," item 2 rec "," item 3 rec "," item 4 rec)
  ]
  file-close
  output-print (word ">>> Validation weekly CSV exported: " fname)
end

; ===========================================================
;  MUESTREO: robustez y exportacion de estados y episodios
; ===========================================================
; Nada de esta seccion consume numeros aleatorios: se recorre `sort zones` (orden por who)
; y se leen agentes y parches sueltos con `of`, sin `ask` sobre agentsets ni `one-of`.

to-report model-id report "v5_2_export" end

; Robustez (brief 7.4): fija uno de los 4 parametros del top del PRCC en su P10 o P90
; (percentiles de los 1000 sorteos de la validacion v5.2). Se ejecuta tras
; setup-submodel-params, dentro de with-local-randomness: el resto de sorteos y el flujo
; de `go` no cambian (numeros aleatorios comunes con el escenario base).
to apply-robust-scenario
  if robust-scenario = "mu-max-rt_P10"        [ set mu-max-rt 0.00475962  set mu-max-at mu-max-rt ]
  if robust-scenario = "mu-max-rt_P90"        [ set mu-max-rt 0.0119788   set mu-max-at mu-max-rt ]
  if robust-scenario = "maintenance-load_P10" [ set maintenance-load 14.3439 ]
  if robust-scenario = "maintenance-load_P90" [ set maintenance-load 430.382 ]
  if robust-scenario = "random-load_P10"      [ set random-load 44.5021 ]
  if robust-scenario = "random-load_P90"      [ set random-load 1526.92 ]
  if robust-scenario = "p31_P10"              [ set-p31 1.00928 ]
  if robust-scenario = "p31_P90"              [ set-p31 35.2761 ]
end

to set-p31 [ v ]
  set p31 v
  set p-transfer replace-item 2 p-transfer (replace-item 0 (item 2 p-transfer) v)
end

to-report contaminated01 [ conc area ]
  report ifelse-value (conc > detect-threshold area) [ 1 ] [ 0 ]
end

; Concentracion y area de un punto de U, con las mismas reglas que el muestreo de validacion.
to-report point-conc [ pt ]
  let ref item 1 pt
  if item 0 pt = "agent" [ report [ z-listeria-concentration ] of ref ]
  if [ m-height ] of ref > 0 [ report [ m-floor-listeria-concentration ] of ref ]
  report [ p-listeria-concentration ] of ref
end

; U = 104 agentes + parches de suelo distintos del plan de validacion.
; Columnas fijas de cada punto: point_id, point_type, zone, room, category, fcs.
to setup-export
  set states-buffer []
  set episodes-buffer []
  set n-deep-cleans 0
  set n-routine-cleans 0
  set exp-points []
  foreach sort zones [ z ->
    set exp-points lput (list "agent" z
      (word "a" [ who ] of z ",agent," [ z-category ] of z "," [ z-location ] of z "," [ z-item-name ] of z ","
            ifelse-value ([ z-category ] of z = 1) [ 1 ] [ 0 ])
      [ z-area ] of z) exp-points
  ]
  let fps remove-duplicates map [ r -> (list item 3 r item 4 r) ] val-floor-plan
  foreach fps [ fp ->
    let px item 0 fp
    let py item 1 fp
    if (px >= min-pxcor and px <= max-pxcor and py >= min-pycor and py <= max-pycor) [
      let p patch px py
      ; sala = la del agente mas cercano (distancia euclidea, empates por who)
      let best-room ""
      let best-d2 1e30
      foreach sort zones [ z ->
        let d2 (([ xcor ] of z - px) ^ 2 + ([ ycor ] of z - py) ^ 2)
        if d2 < best-d2 [ set best-d2 d2  set best-room [ z-location ] of z ]
      ]
      set exp-points lput (list "floor" p (word "f" px "_" py ",floor,3," best-room ",floor-niche,0") [ p-area ] of p) exp-points
    ]
  ]
  set exp-cont n-values length exp-points [ 0 ]
  set ep-start n-values length exp-points [ -1 ]
  set ep-c0 n-values length exp-points [ (list 0 0) ]
  set c-prev [0 0]
end

to record-states [ moment ]
  let pre (word local-seed "," robust-scenario "," week "," day "," moment "," ticks ",")
  foreach exp-points [ pt ->
    let c point-conc pt
    set states-buffer lput (word pre item 2 pt "," contaminated01 c (item 3 pt) "," c) states-buffer
  ]
end

; Episodio de un punto: intervalo continuo de ticks con conc > umbral, medido al inicio de cada
; tick. start_tick = primer tick contaminado; end_tick = primer tick no contaminado (exclusivo).
; Una limpieza "superada" es la aplicada en un tick tras el cual el punto sigue contaminado:
; las aplicadas en [start, end - 1), es decir, C(end - 1) - C(start), con C(t) = limpiezas
; aplicadas antes del tick t.
to track-episodes
  let c-now (list n-routine-cleans n-deep-cleans)
  let i 0
  foreach exp-points [ pt ->
    let cont contaminated01 (point-conc pt) (item 3 pt)
    if cont != item i exp-cont [
      ifelse cont = 1 [
        set ep-start replace-item i ep-start ticks
        set ep-c0 replace-item i ep-c0 c-now
      ] [
        close-episode i c-prev 0
      ]
      set exp-cont replace-item i exp-cont cont
    ]
    set i i + 1
  ]
  set c-prev c-now
end

to close-episode [ i c-end censored ]
  let pt item i exp-points
  let c0 item i ep-c0
  set episodes-buffer lput (word local-seed "," robust-scenario "," first split (item 2 pt) "," ","
                                 item i ep-start "," ticks "," (item 0 c-end - item 0 c0) ","
                                 (item 1 c-end - item 1 c0) "," censored) episodes-buffer
  set ep-start replace-item i ep-start -1
end

; Al final: cierra los episodios abiertos como censurados (end_tick = tick final) y escribe.
to finish-export
  let tag (word robust-scenario "_seed" local-seed)
  let meta (word "# netlogo=" netlogo-version "; model=" model-id "; model_md5=" model-hash
                 "; scenario=" robust-scenario "; rep_seed=" local-seed "; run=" behaviorspace-run-number)
  if export-states? [
    write-csv-lines (word states-dir "/" tag ".csv") meta
      "rep_seed,scenario,week,day,moment,tick,point_id,point_type,zone,room,category,fcs,contaminated,conc" states-buffer
  ]
  if export-episodes? [
    let c-now (list n-routine-cleans n-deep-cleans)
    let i 0
    foreach ep-start [ s ->
      if s >= 0 [ close-episode i c-now 1 ]
      set i i + 1
    ]
    write-csv-lines (word episodes-dir "/" tag ".csv") meta
      "rep_seed,scenario,point_id,start_tick,end_tick,n_routine_cleans_survived,n_deep_cleans_survived,censored" episodes-buffer
  ]
end

to write-csv-lines [ fname meta header rows ]
  carefully [ file-delete fname ] []
  file-open fname
  file-print meta
  file-print header
  foreach rows [ r -> file-print r ]
  file-close
end

; ===========================================================
;  UTILITY REPORTERS
; ===========================================================


; Media geométrica de la concentración entre sitios con carga (>0), por categoría de zona.
;; Devuelve -999 como centinela si no hay ningún sitio con carga.
to-report gm-conc [ cat ]
  let ps [z-listeria-concentration] of zones
            with [ z-category = cat and z-listeria-concentration > 0 ]
  if empty? ps [ report -999 ]
  report (10 ^ (mean map [ x -> log x 10 ] ps))
end

;; Idem pero restringido al punto de entrada del crudo (donde raw-tc deposita).
to-report gm-conc-dump
  let ps [z-listeria-concentration] of zones
            with [ z-location = "dumping-area" and z-listeria-concentration > 0 ]
  if empty? ps [ report -999 ]
  report (10 ^ (mean map [ x -> log x 10 ] ps))
end

to-report npos [ cat ]
  report count zones with [ z-category = cat and z-listeria-concentration > 0 ]
end
; Prevalencia detectable (%) de una categoria de zona, con el umbral
; dependiente del area usado en el resto del modelo. Para metricas de
; BehaviorSpace (analisis de sensibilidad PRCC por zona).
to-report zone-prevalence [ cat ]
  let zs zones with [ z-category = cat ]
  if not any? zs [ report 0 ]
  report 100 * (count zs with [ z-listeria-concentration > 0.1  and z-area <= 100 ] +
                count zs with [ z-listeria-concentration > 0.016 and z-area >  100 ]) /
               count zs
end

; Prevalencia detectable de TODA la planta (todas las zonas), en % (analogo a
; "zones" en Sullivan et al. 2021, distinto de zone-prevalence que filtra por z-category).
to-report all-zone-prevalence
  if not any? zones [ report 0 ]
  report 100 * (count zones with [ z-listeria-concentration > 0.1  and z-area <= 100 ] +
                count zones with [ z-listeria-concentration > 0.016 and z-area >  100 ]) /
               count zones
end

; Acumula prevalencia [all z1 z2 z3] de la fase indicada (pre/beg/mid/end).
to capture-phase [ which ]
  let v (list all-zone-prevalence (zone-prevalence 1) (zone-prevalence 2) (zone-prevalence 3))
  if which = "pre" [ set phase-sum-pre (map + phase-sum-pre v) ]
  if which = "beg" [ set phase-sum-beg (map + phase-sum-beg v) ]
  if which = "mid" [ set phase-sum-mid (map + phase-sum-mid v) ]
  if which = "end" [ set phase-sum-end (map + phase-sum-end v) ]
end

; Prevalencia media por zona x fase en la ventana de meseta, para BehaviorSpace.
;   phase in {"pre","beg","mid","end"}; idx 0=toda la planta, 1=Z1, 2=Z2, 3=Z3.
to-report phase-prev [ phase idx ]
  if phase-days = 0 [ report 0 ]
  let s phase-sum-end
  if phase = "pre" [ set s phase-sum-pre ]
  if phase = "beg" [ set s phase-sum-beg ]
  if phase = "mid" [ set s phase-sum-mid ]
  report (item idx s) / phase-days
end

; ===========================================================
;  EXPORT POR AGENTE para el CLUSTERING estilo Sullivan et al. 2021 (HCPC)
;  Cada reporter devuelve una lista de valores, UN valor por agente `zones`,
;  ordenada por `who` (misma orden en todas las corridas). En R se agrega
;  (mediana sobre las 200 semillas) por agente -> matriz agente x variable.
; ===========================================================
to-report agents-who    report map [ z -> [who] of z ]                  sort-on [who] zones end
to-report agents-item   report map [ z -> [z-item-name] of z ]          sort-on [who] zones end
to-report agents-zcat   report map [ z -> [z-category] of z ]           sort-on [who] zones end
to-report cl-time       report map [ z -> [z-time-contaminated] of z ]  sort-on [who] zones end
to-report cl-maxtime    report map [ z -> [z-max-consec-contam] of z ]  sort-on [who] zones end
to-report cl-contacts   report map [ z -> [z-contacts] of z ]           sort-on [who] zones end
to-report cl-transfers  report map [ z -> [z-transfers] of z ]          sort-on [who] zones end
to-report cl-niches     report map [ z -> [z-niches-established] of z ]  sort-on [who] zones end
to-report cl-food       report map [ z -> [z-food] of z ]               sort-on [who] zones end
to-report cl-zone4      report map [ z -> [z-zone4] of z ]              sort-on [who] zones end
to-report cl-random     report map [ z -> [z-random] of z ]            sort-on [who] zones end
to-report cl-avgconc    report map [ z ->
  ifelse-value ([z-time-contaminated] of z > 0)
    [ ([z-conc-sum] of z) / ([z-time-contaminated] of z) ] [ 0 ] ] sort-on [who] zones end

to-report split [ string delim ]
  report reduce [ [a b] ->
    ifelse-value (b = delim)
      [ lput "" a ]
      [ lput word last a b but-last a ]
  ] fput [""] n-values (length string) [ [i] -> substring string i (i + 1) ]
end

to-report trim [ s ]
  ;; quita espacios al principio y al final y un posible BOM UTF-8 de los CSV
  let result s
  while [ length result > 0 and (first result = " " or first result = "﻿") ] [
    set result but-first result
  ]
  while [ length result > 0 and last result = " " ] [
    set result but-last result
  ]
  report result
end
to-report random-binomial [ n p ]
  set n floor n
  if n <= 0 or p <= 0 [ report 0 ]
  if p >= 1 [ report n ]

  ;; Sorteo exacto para n pequeno. Con n grande, expandir con n-values puede bloquear NetLogo.
  if n <= 10000 [
    report sum n-values n [ ifelse-value (p > random-float 1) [1] [0] ]
  ]

  ;; Aproximacion normal para n grande, acotada a [0, n].
  let mu n * p
  let sigma sqrt (n * p * (1 - p))
  let draw round random-normal mu sigma
  if draw < 0 [ set draw 0 ]
  if draw > n [ set draw n ]
  report draw
end
to-report randomfloat-in-range [ low high ]
  report low + random-float (high - low)
end

to-report random-in-range [ low high ]
  ;; Devuelve un entero uniformemente distribuido en [low, high] inclusive.
  ;; Equivalente al reporter homonimo de Fruit_EnABLe_A.nlogo.
  report low + random (high - low + 1)
end

to-report clamp01 [ x ]
  ;; Trunca x al intervalo cerrado [0, 1]. Usado para garantizar 0 <= raw-tc <= 1.
  report max (list 0 (min (list 1 x)))
end

to-report random-pert [ minval likeval maxval lambda ]
  ;; ATENCION (incoherencia documentada): esta implementacion SOLO equivale a
  ;; una beta-PERT estandar cuando lambda = 4. La media escalada `pm` codifica
  ;; las constantes del caso lambda=4 (el "5*minval" y el denominador "6"),
  ;; de modo que el argumento `lambda` solo afecta al termino del modo en el
  ;; numerador y la varianza queda fijada en pv = 1/36 (sigma = rango/6),
  ;; independientemente de lambda. Para lambda != 4 la distribucion resultante
  ;; NO es la beta-PERT nominal de ese lambda. Las nuevas distribuciones de esta
  ;; tarea (raw-prevalence) usan lambda = 4 a proposito, donde la implementacion
  ;; ES correcta. No se altera el comportamiento historico para lambda != 4
  ;; (otros submodelos) para no romper resultados previos.
  if not (minval <= likeval and likeval <= maxval) [ error "random-pert: bad argument order" ]
  if minval = likeval and likeval = maxval [ report minval ]
  let pv 1 / 36
  let pm (maxval + lambda * likeval - 5 * minval) / (6 * (maxval - minval))
  let tmp pm * (1 - pm) / pv
  let a1 pm * (tmp - 1)
  let a2 (1 - pm) * (tmp - 1)
  let x1 random-gamma a1 1
  let x2 random-gamma a2 1
  report (x1 / (x1 + x2)) * (maxval - minval) + minval
end

to-report random-triangular [ a-min a-mode a-max ]
  if a-min >= a-max or a-min > a-mode or a-mode > a-max [
    error (word "random-triangular bad params: " a-min " " a-mode " " a-max)
  ]
  let r random-float 1.0
  let F (a-mode - a-min) / (a-max - a-min)
  ifelse r < F
    [ report a-min + sqrt (r * (a-max - a-min) * (a-mode - a-min)) ]
    [ report a-max - sqrt ((1 - r) * (a-max - a-min) * (a-max - a-mode)) ]
end

; ===========================================================
;  VISUALIZATION
; ===========================================================

to p-water-recolor
  if p-water = 35 [ set pcolor gray  stop ]  ;; fuera de planta / pared / fondo
  if p-water = 0  [ set pcolor black stop ]
  if p-water = 1  [ set pcolor white stop ]  ;; seco
  if p-water = 2  [ set pcolor sky   stop ]  ;; húmedo
  if p-water = 3  [ set pcolor blue  stop ]  ;; agua visible / charco
  if p-water = 4  [ set pcolor cyan  stop ]  ;; agua de limpieza / post-clean
  if p-water = 5  [ set pcolor gray  stop ]
  if p-water = 6  [ set pcolor gray  stop ]
end

to p-traffic-recolor
  if p-traffic = 35 [ set pcolor gray  stop ]  ;; fuera de planta / pared / fondo
  if p-traffic = 0  [ set pcolor black stop ]  ;; sin tráfico
  if p-traffic = 1  [ set pcolor 68    stop ]  ;; tráfico bajo
  if p-traffic = 2  [ set pcolor 65    stop ]  ;; tráfico medio
  if p-traffic = 3  [ set pcolor 62    stop ]  ;; tráfico alto
  if p-traffic = 5  [ set pcolor gray  stop ]
  if p-traffic = 6  [ set pcolor gray  stop ]
end

to zone-recolor
  if z-item-name = "employee" [ stop ]
  ifelse z-listeria > 0 [
    ; contaminado: tono de rojo proporcional al log de la concentracion
    let shade min (list 9 (1 + round (log (z-listeria-concentration + 0.001) 10) + 6))
    set color (red - 3 + shade)
  ] [
    if z-category = 1 [ set color 8    ]  ; light grey = clean stainless
    if z-category = 2 [ set color 48   ]  ; light yellow = clean plastic
    if z-category = 3 [ set color 38   ]  ; light orange = clean cardboard
  ]
end
@#$#@#$#@
GRAPHICS-WINDOW
390
10
932
373
-1
-1
5.0
1
10
1
1
1
0
0
0
1
-53
53
-23
23
1
1
1
ticks
30.0

BUTTON
10
10
90
50
setup
setup
NIL
1
T
OBSERVER
NIL
NIL
NIL
NIL
1

BUTTON
100
10
180
50
go
go
T
1
T
OBSERVER
NIL
NIL
NIL
NIL
0

BUTTON
190
10
270
50
go once
go
NIL
1
T
OBSERVER
NIL
NIL
NIL
NIL
0

SLIDER
10
60
370
93
local-seed
local-seed
0
1000000
42.0
1
1
NIL
HORIZONTAL

SLIDER
210
60
570
93
time-of-simulation
time-of-simulation
1
52
12.0
1
1
weeks
HORIZONTAL

SLIDER
580
60
870
93
mu-tc
mu-tc
-1.0
0.2
-0.28
0.01
1
log10
HORIZONTAL

SLIDER
580
100
870
133
sd-tc
sd-tc
0.0
1.0
0.2
0.01
1
log10-sd
HORIZONTAL

SWITCH
580
140
870
173
export-files?
export-files?
0
1
-1000

SWITCH
890
60
1230
93
floor-exogenous-intro?
floor-exogenous-intro?
1
1
-1000

SLIDER
580
180
870
213
initial-zone-prevalence
initial-zone-prevalence
0
100
15.0
1
1
%
HORIZONTAL

CHOOSER
10
100
200
145
environment-view
environment-view
"water" "traffic"
0

SWITCH
10
790
260
823
export-states?
export-states?
1
1
-1000

SWITCH
270
790
520
823
export-episodes?
export-episodes?
1
1
-1000

CHOOSER
530
790
780
835
robust-scenario
robust-scenario
"base" "mu-max-rt_P10" "mu-max-rt_P90" "maintenance-load_P10" "maintenance-load_P90" "random-load_P10" "random-load_P90" "p31_P10" "p31_P90"
0

INPUTBOX
10
860
260
920
states-dir
../data/raw/states
1
0
String

INPUTBOX
270
860
520
920
episodes-dir
../data/raw/episodes
1
0
String

INPUTBOX
530
860
780
920
model-hash
NA
1
0
String

MONITOR
10
160
120
205
Week
week
0
1
11

MONITOR
130
160
230
205
Day
day
0
1
11

MONITOR
240
160
370
205
Tick (hour)
ticks
0
1
11

MONITOR
10
215
185
260
Total contaminated zones
count zones with [z-listeria > 0]
0
1
11

MONITOR
195
215
370
260
Total zones
count zones
0
1
11

MONITOR
10
270
185
315
Prevalence - Zone 1 (%)
(count zones with [z-category = 1 and z-listeria > 0] / max (list 1 count zones with [z-category = 1])) * 100
1
1
11

MONITOR
195
270
370
315
Prevalence - Zone 2 (%)
(count zones with [z-category = 2 and z-listeria > 0] / max (list 1 count zones with [z-category = 2])) * 100
1
1
11

MONITOR
10
325
185
370
Prevalence - Zone 3 (%)
(count zones with [z-category = 3 and z-listeria > 0] / max (list 1 count zones with [z-category = 3])) * 100
1
1
11

MONITOR
195
325
370
370
Maintenance events
maintenance-event
0
1
11

MONITOR
10
380
185
425
Dumping area prev (%)
dumping-all-prev
1
1
11

MONITOR
195
380
370
425
Clean room prev (%)
cleanroom-all-prev
1
1
11

MONITOR
10
435
185
480
Packaging area prev (%)
packaging-all-prev
1
1
11

MONITOR
195
435
370
480
Raw introd. events
introduction-raw
0
1
11

MONITOR
380
380
595
425
Mean Prevalence - Before (%)
initial-plant-prevalence
1
1
11

MONITOR
605
380
820
425
Mean Prevalence - After (%)
final-plant-prevalence
1
1
11

MONITOR
380
435
530
480
Belt contam. (%)
belt-prev
1
1
11

MONITOR
540
435
690
480
Drain contam. (%)
drain-prev
1
1
11

MONITOR
700
435
850
480
Employee contam. (%)
employee-prev
1
1
11

MONITOR
860
435
1010
480
Tank contam. (%)
tank-prev
1
1
11

OUTPUT
10
490
370
555
12

PLOT
10
565
700
720
Listeria Prevalence by Area (%)
Time (hours)
Prevalence (%)
0.0
2016.0
0.0
100.0
true
true
"" ""
PENS
"dumping-area" 1.0 0 -2674135 true "" "plot (count zones with [z-location = \"dumping-area\" and z-listeria > 0] / max (list 1 count zones with [z-location = \"dumping-area\"])) * 100"
"clean-room" 1.0 0 -13840069 true "" "plot (count zones with [z-location = \"clean-room\" and z-listeria > 0] / max (list 1 count zones with [z-location = \"clean-room\"])) * 100"
"packaging-area" 1.0 0 -13345367 true "" "plot (count zones with [z-location = \"packaging-area\" and z-listeria > 0] / max (list 1 count zones with [z-location = \"packaging-area\"])) * 100"

PLOT
715
565
1200
720
Listeria Concentration (log10 CFU/cm2)
Time (hours)
log10(CFU/cm2 + 0.001)
0.0
2016.0
-3.0
4.0
true
true
"" ""
PENS
"Zone 1" 1.0 0 -2674135 true "" "if any? zones with [z-category = 1] [plot log (mean [z-listeria-concentration + 0.001] of zones with [z-category = 1]) 10]"
"Zone 2" 1.0 0 -955883 true "" "if any? zones with [z-category = 2] [plot log (mean [z-listeria-concentration + 0.001] of zones with [z-category = 2]) 10]"
"Zone 3" 1.0 0 -7500403 true "" "if any? zones with [z-category = 3] [plot log (mean [z-listeria-concentration + 0.001] of zones with [z-category = 3]) 10]"

PLOT
940
10
1200
360
Overall Plant Prevalence
Time (hours)
Contaminated sites (proportion)
0.0
2016.0
0.0
1.0
true
false
"" ""
PENS
"all zones" 1.0 0 -16777216 true "" "plot (count zones with [z-listeria-concentration > 0.1 and z-area <= 100] + count zones with [z-listeria-concentration > 0.016 and z-area > 100]) / max (list 1 count zones)"

CHOOSER
10
730
180
775
sample-day
sample-day
"Monday" "Tuesday" "Wednesday" "Thursday" "Friday" "Saturday" "Sunday"
4

SLIDER
190
730
460
763
samples-per-event
samples-per-event
5
100
30.0
1
1
zones/event
HORIZONTAL

SWITCH
470
730
640
763
sample-pre-clean?
sample-pre-clean?
0
1
-1000

SWITCH
650
730
820
763
sample-post-clean?
sample-post-clean?
0
1
-1000

MONITOR
830
730
1000
775
Sampling events
sample-event-count
0
1
11

MONITOR
1010
730
1200
775
Sample records (rows)
length sample-records
0
1
11

@#$#@#$#@
## Listeria Fresh Food Plant ABM

### Overview
Agent-based model simulating *Listeria* spp. dynamics in a fresh food processing plant with three production areas: **dumping-area** (raw material intake), **clean-room** (processing), and **packaging-area** (final packaging).

### Time
- 1 tick = 1 hour
- Simulation: 12 weeks = 2016 ticks

### Agents (Zones)
100 surface and personnel agents loaded from `data/agents/agents_smartlist.txt`.
- **Zone 1** (red circles): Food-contact surfaces
- **Zone 2** (orange triangles): Non-food-contact surfaces
- **Zone 3** (grey squares): Environmental surfaces (drains, floors, frames)
- **Employees** (black persons): Mobile contamination vectors

### Key Mechanisms
1. **Raw material introduction**: Contaminated incoming produce transfers Listeria to dumping-area employees
2. **Floor recontamination**: 25% chance per hour of floor-to-equipment transfer during production
3. **Zone-to-zone spread**: Transfer via directed contact-links using material-specific transfer coefficients (5×5 matrix: SS, plastic, cardboard, hand, glove)
4. **Microbial growth**: Monod kinetics with temperature-specific μmax (ambient in dumping/clean-room, refrigeration in packaging)
5. **Cleaning and niche persistence**: Routine/deep-clean reduce cleanable surfaces; non-cleanable niches are not fully cleanable but undergo hourly water-dependent decay and limited indirect deep-clean reduction
6. **Maintenance events**: 4 random events per month introducing 108 CFU

### Operational Schedule (from `data/schedule/hourly-events.csv`)
| Hours | Status |
|-------|--------|
| 0–7 | empty |
| 8 | pre-op |
| 9–12 | production |
| 13 | reduced-production |
| 14 | blowdown-disassembly |
| 20–21 | clean (Mon/Wed/Thu/Sat/Sun) or deep-clean (Tue/Fri) |

### Parameters
| Parameter | Value | Source |
|-----------|-------|--------|
| μmax at ambient (≥20°C) | 0.014–0.183 /hr | Marik et al. 2019 |
| μmax at refrigeration (4±2°C) | -0.0092–0.025 /hr | Marik et al. 2019 |
| Carrying capacity K | 10^6.85 CFU/cm² | FDA/FSIS 2013 |
| Raw material prevalence | 0.003–0.0074 × 2.99 | Adjusted Lm→Listeria spp. |
| Floor prevalence | 0.079 × 2.99 | Sauders et al. 2009 |
| Routine clean reduction | 10^(-1.5 to 0) | Expert elicitation |
| Deep-clean reduction | 10^(-8 to -1.5) | Expert elicitation |
| Non-cleanable niche hourly survival | dry 0.985; moist 0.995; wet 0.998 | Model stability assumption |
| Non-cleanable niche deep-clean effect | 20% chance of 0.1 survival | Model stability assumption |

### Detection Thresholds
- Small surfaces (≤100 cm²): >0.1 CFU/cm²
- Large surfaces (>100 cm²): >0.016 CFU/cm²

### Data Files Required
```
data/agents/agents_smartlist.txt
data/links/dlinks.txt
data/links/links.txt
data/schedule/hourly-events.csv
data/transmission/transfer-tc-matrix-stype.csv
data/transmission/transfer-std-matrix-stype.csv
data/transmission/expert-transfer-min-matrix_produce.csv
data/transmission/expert-transfer-ml-matrix_produce.csv
data/transmission/expert-transfer-max-matrix_produce.csv
data/water/water_high.txt
data/water/water_medium.txt
data/water/water_low.txt
data/traffic/traffic_high.txt
data/traffic/traffic_medium.txt
data/traffic/traffic_low.txt
```

### References
- Sullivan et al. (2021) *Risk Analysis* — retail store ABM framework
- Jung & Qian et al. (2022) — CPS2019 EnABLe produce safety ABMs
- Marik et al. (2019) — Listeria growth kinetics
- FDA/FSIS (2013) — Listeria monocytogenes risk assessment
@#$#@#$#@
default
true
0
Polygon -7500403 true true 150 5 40 250 150 205 260 250

bug
true
0
Circle -7500403 true true 96 182 108
Circle -7500403 true true 110 127 80
Circle -7500403 true true 110 75 80
Line -7500403 true 150 100 80 30
Line -7500403 true 150 100 220 30

circle
false
0
Circle -7500403 true true 0 0 300

person
false
0
Circle -7500403 true true 110 5 80
Polygon -7500403 true true 105 90 120 195 90 285 105 300 135 300 150 225 165 300 195 300 210 285 180 195 195 90
Rectangle -7500403 true true 127 79 172 94
Polygon -7500403 true true 195 90 240 150 225 180 165 105
Polygon -7500403 true true 105 90 60 150 75 180 135 105

square
false
0
Rectangle -7500403 true true 30 30 270 270

triangle
false
0
Polygon -7500403 true true 150 30 15 255 285 255

car
false
0
Polygon -7500403 true true 300 180 279 164 261 144 240 135 226 132 213 106 203 84 185 63 159 50 135 50 75 60 0 150 0 165 0 225 300 225 300 180
Circle -16777216 true false 180 180 90
Circle -16777216 true false 30 180 90
Polygon -16777216 true false 162 80 132 78 134 135 209 135 194 105 189 96 180 89
Circle -7500403 true true 47 195 58
Circle -7500403 true true 195 195 58
@#$#@#$#@
NetLogo 6.2.0
@#$#@#$#@
@#$#@#$#@
@#$#@#$#@
<experiments>
<experiment name="raw_tc_sensitivity_prior" repetitions="1" runMetricsEveryStep="false">
  <setup>setup</setup>
  <go>go</go>
  <timeLimit steps="3361"/>
  <!-- parametros sorteados (verificacion de emparejamiento por semilla) -->
  <metric>mu-tc</metric>
  <metric>sd-tc</metric>
  <metric>raw-tc</metric>
  <metric>raw-prevalence</metric>
  <metric>raw-conc</metric>
  <!-- prevalencia final y series semanales (meseta) -->
  <metric>final-plant-prevalence</metric>
  <metric>total-prev-list</metric>
  <metric>dumping-all-prev-list</metric>
  <metric>cleanroom-all-prev-list</metric>
  <metric>packaging-all-prev-list</metric>
  <metric>z1-all-prev-list</metric>
  <metric>z2-all-prev-list</metric>
  <metric>z3-all-prev-list</metric>
  <!-- pre/post limpieza (viernes deep-clean): listas de [week prev] -->
  <metric>friday-prev-before-clean</metric>
  <metric>friday-prev-after-clean</metric>
  <!-- trazabilidad de contaminacion -->
  <metric>introduction-raw</metric>
  <metric>sum-raw-load</metric>
  <metric>sum-raw-transfer</metric>
  <metric>zone-to-zone</metric>
  <metric>maintenance-event</metric>
  <metric>floor-introduction</metric>
  <!-- TRATAMIENTO: mu-tc (mismas semillas en los 3) -->
  <enumeratedValueSet variable="mu-tc">
    <value value="-0.45"/>
    <value value="-0.28"/>
    <value value="-0.10"/>
  </enumeratedValueSet>
  <steppedValueSet variable="local-seed" first="1" step="1" last="100"/>
  <!-- CONSTANTES entre escenarios -->
  <enumeratedValueSet variable="sd-tc"><value value="0.20"/></enumeratedValueSet>
  <enumeratedValueSet variable="time-of-simulation"><value value="20"/></enumeratedValueSet>
  <enumeratedValueSet variable="export-files?"><value value="false"/></enumeratedValueSet>
  <enumeratedValueSet variable="environment-view"><value value="&quot;water&quot;"/></enumeratedValueSet>
  <enumeratedValueSet variable="sample-day"><value value="&quot;Friday&quot;"/></enumeratedValueSet>
  <enumeratedValueSet variable="samples-per-event"><value value="30"/></enumeratedValueSet>
  <enumeratedValueSet variable="sample-pre-clean?"><value value="false"/></enumeratedValueSet>
  <enumeratedValueSet variable="sample-post-clean?"><value value="false"/></enumeratedValueSet>
</experiment>
</experiments>
@#$#@#$#@
@#$#@#$#@
default
0.0
-0.2 0 0.0 1.0
0.0 1 1.0 0.0
0.2 0 0.0 1.0
link direction
true
0
Line -7500403 true 150 150 90 180
Line -7500403 true 150 150 210 180
@#$#@#$#@
1
@#$#@#$#@
