# Setul de date al laboratorului

Identificatorii și legăturile din acest set sunt simulate. Scenariile includ candidați aflați aproape de modul fără o asociere cunoscută, asocieri cunoscute aflate la distanță dar cu adnotări de căi comune, un nod cu multe conexiuni și o pereche de proteine într-o componentă separată. Etichetele joacă rolul unui catalog incomplet. Predictorii și etichetele provin din aceeași construcție de scenarii, astfel că rezultatele ilustrează evaluarea pe setul didactic.

| Fișier | Ce reprezintă un rând |
|---|---|
| `proteins.csv` | Un identificator de proteină. Graful are 123 de noduri. |
| `interactions.csv` | O interacțiune proteină–proteină, nedirecționată și neponderată. |
| `drugs.csv` | Unul dintre cele 72 de medicamente, cu adnotările de căi biologice separate prin punct și virgulă. |
| `targets.csv` | Relația dintre un medicament și o proteină țintă. Un medicament are între una și trei ținte. |
| `diseases.csv` | Una dintre cele 12 boli, cu adnotările de căi biologice și apartenența la partiția fixă. |
| `modules.csv` | Relația dintre o boală și o proteină din modulul ei. Fiecare modul are trei proteine. |
| `pair_features.csv` | O pereche candidat, cu cei trei predictori definiți mai jos. Sunt incluse toate cele 12 × 72 de perechi. |
| `associations.csv` | Starea perechii în catalog, stocată separat de predictori și de muchiile grafului. Fiecare boală are trei asocieri cunoscute. |
| `reference_scores.csv` | Scorurile modelelor de referință pe test, folosite în Demo 2. Exercițiul 2 citește predictorii și etichetele prin funcția comună de încărcare. |

**Predictori.** `distance` este media distanțelor minime dintre fiecare țintă a medicamentului și orice proteină din modulul bolii, în număr de muchii. Dacă o țintă face parte chiar din modul, contribuie cu zero. `target_count` este numărul de ținte ale medicamentului. `pathway_overlap` este similaritatea Jaccard între seturile de adnotări, adică numărul de căi comune împărțit la numărul de căi din reuniune. Adnotările au fost construite ca să ofere semnal în scenariile simulate. Pe date reale, adnotările preluate din evidențele de indicații pot introduce în predictori informație despre etichetă.

**Graful și referința.** Identificatorii de medicamente și de boli desemnează seturi de proteine. Drumurile traversează exclusiv graful de interacțiuni proteină–proteină. Etichetele din catalog sunt separate de graf. Un identificator necunoscut în graf produce o eroare de intrare. Pentru un candidat cu o țintă de la care modulul este inaccesibil, distanța este nedefinită. Toate perechile din tabelul de predictori au ținte accesibile din modulul corespunzător. Cele două proteine din componenta separată ilustrează regula de accesibilitate. Pentru referința cu potrivire după grad, modulul rămâne fix, iar eșantionarea se face dintre proteinele accesibile din afara lui. Țintele observate pot fi eșantionate dacă îndeplinesc aceste criterii. Regula permite o distanță observată de zero, dar definește referința pe proteine din afara modulului.

**Partiție și etichete.** Bolile `D03`, `D06`, `D09` și `D12` sunt rezervate pentru test. Medicamentele se pot repeta între antrenare și test. Întrebarea evaluării este cum ordonează modelul aceeași bibliotecă de medicamente pentru boli noi. `known` marchează o asociere cunoscută. `unlabeled` marchează o stare necunoscută, codificată cu 0 doar pentru antrenare. La egalitate de scor, candidații sunt ordonați după identificatorul medicamentului. Recall@5 împarte numărul asocierilor cunoscute din primele cinci poziții la numărul total de asocieri cunoscute pentru boala respectivă, iar macro recall@5 este media pe boli, cu ponderi egale. Scorul modelului estimează eticheta de lucru și este folosit pentru ordonare.

**Reproducere.** Din directorul laboratorului, `python tools/build_dataset.py` regenerează tabelele de bază cu seed 31, fără surse de date externe. Scorurile de referință provin din scikit-learn 1.5.2, cu `StandardScaler` ajustat pe setul de antrenare și `LogisticRegression` cu regularizare L2 implicită și `max_iter=1000`. Primul model folosește toți cei trei predictori, iar al doilea se antrenează fără măsura de suprapunere a căilor. Pentru demonstrație se folosesc scorurile salvate. Modelul nul din Exercițiul 1 este o variantă didactică, cu modul fix, a măsurii de proximitate descrise de [Guney și colab. (2016)](https://www.nature.com/articles/ncomms10331).
