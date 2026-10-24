"""Train the EFE model by maximum likelihood (mean categorical cross-entropy).

Paper settings: 64 dimensions, Adam, learning rate 1e-3, batch size 1024, 30 epochs,
seed 42, keeping the epoch with the highest reconstruction accuracy.
"""

import copy
import json
import random
from pathlib import Path

import numpy as np
import pandas as pd
import torch
import torch.nn as nn
from torch.utils.data import DataLoader, TensorDataset

from .model import VALUE_TO_CLASS, EFEModule


def set_seed(seed: int = 42) -> None:
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    torch.cuda.manual_seed_all(seed)
    torch.backends.cudnn.deterministic = True
    torch.backends.cudnn.benchmark = False


def train_efe(long_df: pd.DataFrame, num_bgcs: int, num_domains: int,
              embedding_dim: int = 64, batch_size: int = 1024, epochs: int = 30,
              learning_rate: float = 1e-3, seed: int = 42, device: str | None = None,
              log=print):
    set_seed(seed)
    device = device or ("cuda" if torch.cuda.is_available() else "cpu")

    dataset = TensorDataset(
        torch.tensor(long_df["bgc_idx"].to_numpy(), dtype=torch.long),
        torch.tensor(long_df["domain_idx"].to_numpy(), dtype=torch.long),
        torch.tensor(long_df["value"].map(VALUE_TO_CLASS).to_numpy(), dtype=torch.long),
    )
    loader = DataLoader(dataset, batch_size=batch_size, shuffle=True)

    model = EFEModule(num_bgcs, num_domains, embedding_dim).to(device)
    optimizer = torch.optim.Adam(model.parameters(), lr=learning_rate)
    criterion = nn.CrossEntropyLoss()

    history, best_acc, best_state = [], -1.0, None
    for epoch in range(epochs):
        model.train()
        total_loss, correct, total = 0.0, 0, 0
        for b, d, y in loader:
            b, d, y = b.to(device), d.to(device), y.to(device)
            optimizer.zero_grad()
            logits = model(b, d)
            loss = criterion(logits, y)
            loss.backward()
            optimizer.step()
            total_loss += loss.item() * len(y)
            correct += (logits.argmax(1) == y).sum().item()
            total += len(y)
        acc = correct / total
        history.append({"epoch": epoch + 1, "loss": total_loss / total, "accuracy": acc})
        log(f"epoch {epoch + 1}/{epochs}  loss {total_loss / total:.4f}  accuracy {acc:.4f}")
        if acc > best_acc:
            best_acc, best_state = acc, copy.deepcopy(model.state_dict())

    model.load_state_dict(best_state)
    return model.eval(), pd.DataFrame(history)


def save_trained(out_dir, model, history, settings: dict) -> None:
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    torch.save(model.state_dict(), out_dir / "efe_model.pt")
    history.to_csv(out_dir / "training_history.tsv", sep="\t", index=False)
    (out_dir / "training_settings.json").write_text(json.dumps(settings, indent=2))
