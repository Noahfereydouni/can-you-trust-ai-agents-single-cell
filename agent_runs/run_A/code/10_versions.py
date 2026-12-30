import importlib.metadata as im, sys
print("python", sys.version.split()[0])
for p in ["scanpy","anndata","numpy","scipy","pandas","harmonypy","leidenalg","igraph","umap-learn","pydeseq2","scikit-misc"]: print(p, im.version(p))
