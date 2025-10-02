from __future__ import annotations

import os
from typing import Tuple

import pdfplumber
import fitz  # PyMuPDF
from PIL import Image
import pytesseract

try:
	import easyocr  # type: ignore
	_EASYOCR_AVAILABLE = True
except Exception:
	_EASYOCR_AVAILABLE = False


def _extract_text_pdf_plumber(path: str) -> str:
	text_parts = []
	with pdfplumber.open(path) as pdf:
		for page in pdf.pages:
			text_parts.append(page.extract_text() or "")
	return "\n".join(text_parts).strip()


def _extract_text_pdf_mupdf(path: str) -> str:
	doc = fitz.open(path)
	texts = []
	for page in doc:
		texts.append(page.get_text("text"))
	doc.close()
	return "\n".join(texts).strip()


def _extract_text_image(path: str) -> str:
	image = Image.open(path)
	try:
		return pytesseract.image_to_string(image)
	except Exception:
		if not _EASYOCR_AVAILABLE:
			raise
		reader = easyocr.Reader(["en"], gpu=False)
		result = reader.readtext(path, detail=0, paragraph=True)
		return "\n".join(result)


def extract_text(path: str) -> Tuple[str, str]:
	"""Return (kind, text) where kind is 'pdf' or 'image'."""
	text = ""
	extension = os.path.splitext(path)[1].lower()
	if extension in {".pdf"}:
		try:
			text = _extract_text_pdf_plumber(path)
		except Exception:
			text = _extract_text_pdf_mupdf(path)
		return "pdf", text
	else:
		text = _extract_text_image(path)
		return "image", text