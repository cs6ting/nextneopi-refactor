"""Run one bounded, offline MLX request with an isolated Python interpreter.

This module is also the worker entry point. The web process never imports MLX.
"""

import json
import os
from dataclasses import dataclass
from pathlib import Path
from subprocess import SubprocessError, run
from threading import BoundedSemaphore

_SLOT = BoundedSemaphore(1)


@dataclass(frozen=True)
class MLXModel:
    directory: Path
    python: Path

    @classmethod
    def from_local(cls, directory: Path, python: Path):
        directory = directory.expanduser().resolve()
        # Preserve the venv launcher instead of dereferencing its interpreter symlink.
        python = python.expanduser().absolute()
        if not (python.is_file() and os.access(python, os.X_OK)):
            raise ValueError("找不到 MLX 的 Python 解释器。")
        if not (all((directory / name).is_file() for name in ("config.json", "tokenizer.json"))
                and any(directory.glob("*.safetensors"))):
            raise ValueError("MLX 需要本机模型目录，包含配置、分词器和 safetensors 权重。")
        return cls(directory, python)

    def __str__(self):
        return self.directory.name

    def generate(self, instruction: str, context: dict) -> tuple[str, dict]:
        messages = [
            {"role": "system", "content": instruction},
            {"role": "user", "content": json.dumps(context, ensure_ascii=False, separators=(",", ":"))},
        ]
        if not _SLOT.acquire(timeout=3):
            raise RuntimeError("本机模型正忙")
        try:
            # The CLI operator supplies both paths. No field in a web request can change argv.
            completed = run(
                [str(self.python), "-I", "-B", str(Path(__file__).resolve()), str(self.directory)],
                input=json.dumps(messages, ensure_ascii=False).encode(), capture_output=True,
                timeout=60, check=True,
                env={"HOME": str(Path.home()), "PATH": os.defpath, "HF_HUB_OFFLINE": "1",
                     "TRANSFORMERS_OFFLINE": "1", "HF_HUB_DISABLE_TELEMETRY": "1",
                     "TOKENIZERS_PARALLELISM": "false"},
            )
            packet = json.loads(completed.stdout)
            return packet["text"], {"input_tokens": packet["input_tokens"], "output_tokens": packet["output_tokens"]}
        except (SubprocessError, OSError, KeyError, TypeError, ValueError) as exc:
            raise RuntimeError("本机 MLX 未能返回结果") from exc
        finally:
            _SLOT.release()


def _worker():
    import sys

    from mlx_lm import load, stream_generate
    from mlx_lm.sample_utils import make_sampler

    model, tokenizer = load(
        sys.argv[1], tokenizer_config={"trust_remote_code": False, "local_files_only": True},
        trust_remote_code=False,
    )
    messages = json.load(sys.stdin)
    prompt = tokenizer.apply_chat_template(messages, tokenize=False, add_generation_prompt=True)
    chunks = []
    for token in stream_generate(model, tokenizer, prompt, max_tokens=192, sampler=make_sampler(temp=0.0)):
        chunks.append(token.text)
    if not chunks or token.finish_reason != "stop":
        raise RuntimeError("Incomplete model response")
    print(json.dumps({"text": "".join(chunks), "input_tokens": token.prompt_tokens,
                      "output_tokens": token.generation_tokens}))


if __name__ == "__main__":
    _worker()
