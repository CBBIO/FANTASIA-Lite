import re

import pytest
import torch

from src.generate_embeddings import _pool_hidden_states, _residue_mask, preprocess_sequence


class Tokenizer:
    def __init__(self, bos=False):
        self.bos = bos

    def encode(self, text, add_special_tokens=False):
        special = {"<AA2fold>": 80, "<fold2AA>": 81, "[NLU]": 82}
        parts = re.findall(r"<AA2fold>|<fold2AA>|\[NLU\]|[A-Za-z]", text)
        return [special[p] if p in special else ord(p.upper()) - 64 for p in parts]

    def batch(self, texts):
        rows = [([90] if self.bos else []) + self.encode(text) + [91] for text in texts]
        width = max(map(len, rows))
        return {"input_ids": torch.tensor([r + [0] * (width - len(r)) for r in rows]),
                "attention_mask": torch.tensor([[1] * len(r) + [0] * (width - len(r)) for r in rows])}


@pytest.mark.parametrize("model_name", ["esm2", "prot_t5", "prost_t5", "ankh3"])
def test_pooling_excludes_special_tokens_and_padding(model_name):
    tokenizer = Tokenizer(bos=model_name == "esm2")
    sequences = [preprocess_sequence(seq, model_name) for seq in ("ACD", "A")]
    inputs = tokenizer.batch(sequences)
    mask = _residue_mask(tokenizer, inputs, sequences)
    hidden = inputs["input_ids"].float().unsqueeze(-1)
    pooled = _pool_hidden_states(hidden, mask, model_name=model_name)
    assert pooled[:, 0].tolist() == pytest.approx([8 / 3, 1])


def test_empty_sequence_rejected():
    tokenizer = Tokenizer()
    with pytest.raises(ValueError, match="no residues"):
        _residue_mask(tokenizer, tokenizer.batch([""]), [""])
