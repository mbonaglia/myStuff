import json
import os
import click

from .ocr import extract_text
from .parser import parse_text
from .compiler import compile_all


@click.group()
def main():
	"""Compile a user-provided D&D 5e character sheet (PDF or image)."""
	pass


@main.command()
@click.argument("input_path", type=click.Path(exists=True, dir_okay=False))
@click.option("--out", "out_dir", type=click.Path(file_okay=False), default="./build", show_default=True)
@click.option("--dump-text", is_flag=True, help="Also write raw OCR text to build dir")
def compile(input_path: str, out_dir: str, dump_text: bool):
	kind, text = extract_text(input_path)
	data = parse_text(text)
	artifacts = compile_all(data, out_dir)
	if dump_text:
		os.makedirs(out_dir, exist_ok=True)
		with open(os.path.join(out_dir, "raw_text.txt"), "w", encoding="utf-8") as f:
			f.write(text)
	click.echo(json.dumps(artifacts.model_dump(exclude_none=True), indent=2))


if __name__ == "__main__":
	main()