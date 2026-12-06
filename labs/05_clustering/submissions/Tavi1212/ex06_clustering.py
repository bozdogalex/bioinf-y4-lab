"""
Exercițiu 6 — Clustering pe date de cancer mamar (toy dataset)

Instrucțiuni:
1. Încărcați dataset-ul WDBC (breast cancer) de pe UCI Repository.
2. Preprocesați datele: eliminați coloanele irelevante și transformați diagnosticul în valori numerice.
3. Standardizați datele.
4. Implementați și vizualizați clustering-ul folosind:
   - Hierarchical clustering (dendrogramă),
   - K-means (K=2, PCA vizualizare),
   - DBSCAN (PCA vizualizare).
5. Salvați rezultatele în folderul submissions/<handle>/:
   - clusters_<handle>.csv
   - hierarchical_<handle>.png
   - kmeans_<handle>.png
   - dbscan_<handle>.png
"""

import pandas as pd
import matplotlib.pyplot as plt
from sklearn.preprocessing import StandardScaler
from pathlib import Path

from scipy.cluster.hierarchy import dendrogram, linkage
from sklearn.cluster import KMeans, DBSCAN
from sklearn.decomposition import PCA

HANDLE = "Tavi1212"

if __name__ == "__main__":
    # 1: Incarcare dataset
    url = "https://archive.ics.uci.edu/ml/machine-learning-databases/breast-cancer-wisconsin/wdbc.data"
    base = ["radius", "texture", "perimeter", "area", "smoothness",
            "compactness", "concavity", "concave_points", "symmetry",
            "fractal_dimension"]
    cols = ["ID", "Diagnosis"] + [f"{f}_{s}" for s in ("mean", "se", "worst")
                                  for f in base]
    df = pd.read_csv(url, header=None, names=cols)

    # 2: Preprocesare
    # Eliminare coloana ID
    df = df.drop(columns=["ID"])
    df["Diagnosis"] = df["Diagnosis"].map({"M": 1, "B": 0})

    # TODO 3: Standardizare
    X = df.drop(columns=["Diagnosis"])
    scaler = StandardScaler()
    X_scaled = scaler.fit_transform(X)

    # Director pentru rezultate
    output_dir = Path(f"labs/05_clustering/submissions/{HANDLE}")
    output_dir.mkdir(parents=True, exist_ok=True)

    # PCA refolosit pentru ploturile K-means si DBSCAN
    X_pca = PCA(n_components=2).fit_transform(X_scaled)

    # 4: Hierarchical Clustering
    Z = linkage(X_scaled, method="average")
    plt.figure(figsize=(12, 6))
    dendrogram(Z, truncate_mode="lastp", p=30, leaf_rotation=90)
    plt.title("Hierarchical clustering (average linkage)")
    plt.xlabel("Samples (truncated)")
    plt.ylabel("Distance")
    plt.tight_layout()
    plt.savefig(output_dir / f"hierarchical_{HANDLE}.png", dpi=150)
    plt.close()

    # 5: K-means Clustering
    kmeans = KMeans(n_clusters=2, random_state=42, n_init=10)
    df["KMeans_Cluster"] = kmeans.fit_predict(X_scaled)

    plt.figure(figsize=(8, 6))
    plt.scatter(X_pca[:, 0], X_pca[:, 1], c=df["KMeans_Cluster"], cmap="coolwarm", s=20)
    plt.title("K-means (K=2) on PCA projection")
    plt.xlabel("PC1")
    plt.ylabel("PC2")
    plt.tight_layout()
    plt.savefig(output_dir / f"kmeans_{HANDLE}.png", dpi=150)
    plt.close()

    # DBSCAN Clustering

    # Exemple pentru valori diferite de eps
    # Niciuna nu a separat vizibil datele in 2 clustere
    for eps in [1.5, 1.6, 1.7, 1.8, 1.9, 2, 3, 4, 5]:
        labels = DBSCAN(eps=eps, min_samples=5).fit_predict(X_scaled)
        print(f"eps={eps}: clusters={len(set(labels) - {-1})}, noise={(labels == -1).sum()}")

    dbscan = DBSCAN(eps=1.8, min_samples=5)
    df["DBSCAN_Cluster"] = dbscan.fit_predict(X_scaled)

    plt.figure(figsize=(8, 6))
    plt.scatter(X_pca[:, 0], X_pca[:, 1], c=df["DBSCAN_Cluster"], cmap="viridis", s=20)
    plt.title("DBSCAN on PCA projection (-1 = noise)")
    plt.xlabel("PC1")
    plt.ylabel("PC2")
    plt.tight_layout()
    plt.savefig(output_dir / f"dbscan_{HANDLE}.png", dpi=150)
    plt.close()

    # 7: Salvare rezultate
    df[["Diagnosis", "KMeans_Cluster", "DBSCAN_Cluster"]].to_csv(
        output_dir / f"clusters_{HANDLE}.csv", index=False
    )
