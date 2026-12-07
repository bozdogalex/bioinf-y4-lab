# Tema 9 · Prioritizarea perechilor medicament–boală

> **Predare 2026–2027:** toate soluțiile și PR-urile de evaluare rămân în repository-ul vostru **privat**, partajat cu `bozdogalex`. Trimiteți linkul PR și commit SHA în LMS. [Ghid de predare](../../docs/git-workflow.md).

Folosiți [datele simulate și partiția fixă](data/README.md) din laborator. Rulați fiecare demonstrație înainte de exercițiul corespunzător.

## Exercițiul 1 · Cum se schimbă clasamentul când ținem cont de grad?

Completați cele trei secțiuni `TODO` din `ex01_network_ranking.py`. Pentru fiecare țintă a medicamentului, căutați în dicționarul furnizat distanța până la cea mai apropiată proteină din modulul bolii. Calculați media pe toate țintele. O țintă aflată chiar în modul contribuie cu distanța zero. Dacă de la o țintă nu există niciun drum până la modul, marcați candidatul ca neevaluabil și explicați regula.

La fiecare replicare a modelului nul, selectați același număr de proteine de fiecare grad ca în setul de ținte observat. Într-o replicare, fiecare proteină se poate alege o singură dată. Între replicări, aceeași proteină se poate alege din nou. Grupele furnizate conțin proteine din care se poate ajunge la modul și care se află în afara lui. Calculați media distanțelor de referință și scorul `z = (d − μ) / σ`, folosind deviația standard a populației simulate (`ddof=0`). Un z mai mic indică o distanță observată neobișnuit de mică față de referința candidatului. Scriptul marchează grupele insuficiente. Dacă toate replicările au aceeași valoare, scorul z rămâne nedefinit.

Rulați analiza pentru `D03`. Alegeți doi candidați cu scoruri valide a căror ordine relativă se schimbă între clasamentul brut și cel ajustat. Raportați numărul de ținte, distanța, media modelului nul, scorul z și pozițiile din cele două clasamente. Folosiți tabelul cu drumuri pentru a explica legătura unuia dintre candidați cu modulul. Descrieți o ipoteză despre graf sau adnotări care v-ar putea schimba interpretarea.

## Exercițiul 2 · Regăsește modelul supravegheat mai multe asocieri cunoscute?

Completați cele trei secțiuni `TODO` din `ex02_ml_ranking.py`. Păstrați partiția fixă pe boli. Ajustați `StandardScaler` și regresia logistică în același pipeline, pe rândurile de antrenare. Folosiți eticheta 1 pentru asocierile cunoscute și 0 drept etichetă de lucru pentru perechile neetichetate. Pentru fiecare pereche din test, calculați scorul continuu al clasei 1.

Comparați trei clasamente pe aceiași 72 de candidați ai fiecărei boli din test:

- Proximitate brută, cu distanțele mai mici pe primele poziții.
- Regresie logistică pe distanță, număr de ținte și suprapunerea adnotărilor de căi biologice.
- Regresie logistică antrenată din nou, doar pe distanță și număr de ținte.

Raportați câte asocieri cunoscute apar în top 5 pentru fiecare boală și media valorilor recall@5 pe boli. Alegeți un candidat pentru `D06`, `D09` sau `D12` care își schimbă semnificativ poziția. Explicați schimbarea folosind valorile predictorilor și rezultatul antrenării fără predictorul de suprapunere. Precizați ce măsoară recall@5 în raport cu acest catalog și ce informație suplimentară ar susține investigarea candidatului. Acest exercițiu folosește tabelul de predictori furnizat și se poate rula separat de primul.

Deschideți experimentul **BIOINF-Y4 Lab09** în MLflow. În rularea `exercise02`, comparați cele trei metode și notați ID-ul rulării părinte, cele trei valori macro recall@5 și o boală din test pentru care eliminarea suprapunerii de căi biologice schimbă rezultatul. Folosiți valorile pe boală pentru a susține comparația. Instrucțiunile de pornire sunt în [README](README.md#compararea-rulărilor-în-mlflow).

## Predare

În `labs/09_repurposing/submissions/<handle>/`, adăugați cele două copii completate ale scheletelor și un raport scurt în Markdown cu tabelele comparative și interpretarea. Notați boala, numărul de replicări și valoarea seed folosită la Exercițiul 1, precum și ID-ul rulării MLflow de la Exercițiul 2. Păstrați local fișierele generate și directorul `mlruns/`. Completați checklistul PR.

Dacă ați folosit instrumente de IA, menționați explicit în raport contribuția lor și cum ați verificat rezultatul. Consultați [politica de atribuire a cursului](../../docs/policies.md).

| Criteriu | Puncte |
|---|---:|
| Distanța medie până la modul, inclusiv suprapunerea cu modulul și țintele fără drum | 2 |
| Eșantionare cu potrivire după grad și rezumat corect al distribuției nule | 2 |
| Explicarea unei schimbări de poziție pe baza drumurilor și a modelului nul | 1 |
| Preprocesare pe datele de antrenare și clasamente valide pentru ambele modele | 2 |
| Comparație pe același set de test, recall@5 pe boli și macro recall@5, cu dovezi din MLflow | 2 |
| Interpretarea contribuției predictorului eliminat și un pas concret de verificare biologică | 1 |
