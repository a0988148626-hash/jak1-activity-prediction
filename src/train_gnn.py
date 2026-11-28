"""Train a small CPU-friendly Graph Isomorphism Network (GIN) regressor to
predict JAK1 pActivity directly from molecular graphs, using the same
scaffold split as the fingerprint baselines.

This is a simplified GIN, not a reimplementation of Attentive FP/MTATFP
(github.com/Yimeng-Wang/JAK-MTATFP) - it borrows only the general idea of
learning atom-level representations with message passing instead of
hand-built fingerprints, scaled down to fit a CPU-only, few-thousand-molecule
setting.
"""
import json
import time
import numpy as np
import pandas as pd
import torch
import torch.nn.functional as F
from torch_geometric.loader import DataLoader
from torch_geometric.data import Data
from torch_geometric.nn import GINConv, global_mean_pool
from rdkit import Chem
from rdkit import RDLogger
from sklearn.metrics import r2_score, mean_squared_error, mean_absolute_error

RDLogger.DisableLog("rdApp.*")
torch.manual_seed(42)

DATA_PATH = "data/processed/jak1_dataset.csv"
RESULTS_PATH = "results/gnn_metrics.json"

ATOM_LIST = ["C", "N", "O", "F", "S", "Cl", "Br", "I", "P", "B"]
HYBRID_LIST = [Chem.HybridizationType.SP, Chem.HybridizationType.SP2, Chem.HybridizationType.SP3]


def one_hot(val, choices):
    vec = [0] * (len(choices) + 1)
    if val in choices:
        vec[choices.index(val)] = 1
    else:
        vec[-1] = 1
    return vec


def atom_features(atom):
    feats = one_hot(atom.GetSymbol(), ATOM_LIST)
    feats += one_hot(atom.GetDegree(), [0, 1, 2, 3, 4])
    feats += one_hot(atom.GetFormalCharge(), [-1, 0, 1])
    feats += one_hot(atom.GetHybridization(), HYBRID_LIST)
    feats += [1 if atom.GetIsAromatic() else 0]
    feats += [1 if atom.IsInRing() else 0]
    feats += one_hot(atom.GetTotalNumHs(), [0, 1, 2, 3])
    return feats


def mol_to_graph(smiles, y):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None or mol.GetNumAtoms() == 0:
        return None
    x = torch.tensor([atom_features(a) for a in mol.GetAtoms()], dtype=torch.float)
    edges = []
    for bond in mol.GetBonds():
        i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        edges.append((i, j))
        edges.append((j, i))
    if not edges:
        return None
    edge_index = torch.tensor(edges, dtype=torch.long).t().contiguous()
    return Data(x=x, edge_index=edge_index, y=torch.tensor([y], dtype=torch.float))


class GIN(torch.nn.Module):
    def __init__(self, in_dim, hidden_dim=64, num_layers=3, dropout=0.2):
        super().__init__()
        self.convs = torch.nn.ModuleList()
        self.bns = torch.nn.ModuleList()
        dim = in_dim
        for _ in range(num_layers):
            mlp = torch.nn.Sequential(
                torch.nn.Linear(dim, hidden_dim), torch.nn.ReLU(),
                torch.nn.Linear(hidden_dim, hidden_dim),
            )
            self.convs.append(GINConv(mlp))
            self.bns.append(torch.nn.BatchNorm1d(hidden_dim))
            dim = hidden_dim
        self.dropout = dropout
        self.head = torch.nn.Sequential(
            torch.nn.Linear(hidden_dim, hidden_dim), torch.nn.ReLU(),
            torch.nn.Linear(hidden_dim, 1),
        )

    def forward(self, data):
        x, edge_index, batch = data.x, data.edge_index, data.batch
        for conv, bn in zip(self.convs, self.bns):
            x = conv(x, edge_index)
            x = bn(x)
            x = F.relu(x)
            x = F.dropout(x, p=self.dropout, training=self.training)
        x = global_mean_pool(x, batch)
        return self.head(x).squeeze(-1)


def evaluate(model, loader):
    model.eval()
    preds, trues = [], []
    with torch.no_grad():
        for batch in loader:
            pred = model(batch)
            preds.append(pred.numpy())
            trues.append(batch.y.numpy())
    preds = np.concatenate(preds)
    trues = np.concatenate(trues)
    return {
        "r2": r2_score(trues, preds),
        "rmse": float(np.sqrt(mean_squared_error(trues, preds))),
        "mae": float(mean_absolute_error(trues, preds)),
        "n": int(len(trues)),
    }


def main():
    df = pd.read_csv(DATA_PATH)
    graphs = {"train": [], "val": [], "test": []}
    n_failed = 0
    for _, row in df.iterrows():
        g = mol_to_graph(row["canonical_smiles"], row["pActivity"])
        if g is None:
            n_failed += 1
            continue
        graphs[row["split"]].append(g)
    print(f"Graphs built: train={len(graphs['train'])} val={len(graphs['val'])} "
          f"test={len(graphs['test'])} (failed={n_failed})")

    train_loader = DataLoader(graphs["train"], batch_size=64, shuffle=True)
    val_loader = DataLoader(graphs["val"], batch_size=128)
    test_loader = DataLoader(graphs["test"], batch_size=128)

    in_dim = graphs["train"][0].x.shape[1]
    model = GIN(in_dim)
    optimizer = torch.optim.Adam(model.parameters(), lr=1e-3, weight_decay=1e-5)

    best_val_rmse = float("inf")
    best_state = None
    patience, bad_epochs = 20, 0
    max_epochs = 150

    t0 = time.time()
    for epoch in range(1, max_epochs + 1):
        model.train()
        total_loss = 0.0
        for batch in train_loader:
            optimizer.zero_grad()
            pred = model(batch)
            loss = F.mse_loss(pred, batch.y)
            loss.backward()
            optimizer.step()
            total_loss += loss.item() * batch.num_graphs

        val_metrics = evaluate(model, val_loader)
        if val_metrics["rmse"] < best_val_rmse:
            best_val_rmse = val_metrics["rmse"]
            best_state = {k: v.clone() for k, v in model.state_dict().items()}
            bad_epochs = 0
        else:
            bad_epochs += 1

        if epoch % 10 == 0 or epoch == 1:
            print(f"epoch {epoch}: train_loss={total_loss/len(graphs['train']):.4f} "
                  f"val_r2={val_metrics['r2']:.3f} val_rmse={val_metrics['rmse']:.3f} "
                  f"({time.time()-t0:.0f}s elapsed)")

        if bad_epochs >= patience:
            print(f"Early stopping at epoch {epoch}")
            break

    model.load_state_dict(best_state)
    results = {
        "val": evaluate(model, val_loader),
        "test": evaluate(model, test_loader),
        "epochs_trained": epoch,
        "training_time_sec": time.time() - t0,
        "n_graph_build_failures": n_failed,
    }
    print("\nFinal GIN results:")
    for split in ["val", "test"]:
        m = results[split]
        print(f"  {split}: R2={m['r2']:.3f} RMSE={m['rmse']:.3f} MAE={m['mae']:.3f} (n={m['n']})")

    with open(RESULTS_PATH, "w") as f:
        json.dump(results, f, indent=2)
    print(f"Saved metrics to {RESULTS_PATH}")


if __name__ == "__main__":
    main()
