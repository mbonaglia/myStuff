import re
from typing import Tuple

from .models import CharacterData, AbilityScores
from .rules import proficiency_bonus, ability_modifier


ABILITY_KEYS = {
	"strength": ["strength", "str"],
	"dexterity": ["dexterity", "dex"],
	"constitution": ["constitution", "con"],
	"intelligence": ["intelligence", "int"],
	"wisdom": ["wisdom", "wis"],
	"charisma": ["charisma", "cha"],
}


def _find_int(patterns, text) -> int | None:
	for pat in patterns:
		m = re.search(rf"{pat}[^0-9-]*(-?\d+)", text, re.IGNORECASE)
		if m:
			try:
				return int(m.group(1))
			except Exception:
				pass
	return None


def parse_text(text: str) -> CharacterData:
	data = CharacterData()
	# Basic header fields
	m = re.search(r"character\s*name\s*[:\-]?\s*([A-Za-z'`\- ]{2,})", text, re.IGNORECASE)
	if m:
		data.name = m.group(1).strip()

	m = re.search(r"race\s*[:\-]?\s*([A-Za-z'`\- ]+)", text, re.IGNORECASE)
	if m:
		data.race = m.group(1).strip()

	m = re.search(r"background\s*[:\-]?\s*([A-Za-z'`\- ]+)", text, re.IGNORECASE)
	if m:
		data.background = m.group(1).strip()

	m = re.search(r"alignment\s*[:\-]?\s*([A-Z ]{2,})", text, re.IGNORECASE)
	if m:
		data.alignment = m.group(1).strip()

	m = re.search(r"(class|classes)\s*[:\-]?\s*([A-Za-z0-9 /]+)", text, re.IGNORECASE)
	if m:
		data.classes = m.group(2).strip()

	lvl = _find_int([r"level", r"lvl"], text)
	if lvl is not None:
		data.level = lvl
		data.proficiency_bonus = proficiency_bonus(lvl)

	# Ability scores
	scores = {}
	for key, variants in ABILITY_KEYS.items():
		val = _find_int(variants, text)
		if val is not None:
			scores[key] = val
	data.ability_scores = AbilityScores(**scores)

	# AC, Initiative, Speed, HP
	data.ac = _find_int([r"armor class", r"\bAC\b"], text)
	data.initiative = _find_int([r"initiative"], text)
	data.hp_max = _find_int([r"hit points|hp max|max hp"], text)
	data.hp_current = _find_int([r"current hp|hp current"], text)

	sp_match = re.search(r"speed\s*[:\-]?\s*([0-9]+\s*ft\.?)([^\n]*)", text, re.IGNORECASE)
	if sp_match:
		data.speed = sp_match.group(1).strip()

	return data