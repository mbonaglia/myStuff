from math import floor
from typing import Dict


def ability_modifier(score: int) -> int:
	"""Compute 5e ability modifier using floor((score - 10)/2)."""
	if score is None:
		return 0
	return floor((int(score) - 10) / 2)


# Source: D&D 5e SRD proficiency bonus progression
# Levels 1-4: +2, 5-8: +3, 9-12: +4, 13-16: +5, 17-20: +6
PROFICIENCY_BY_LEVEL: Dict[int, int] = {
	1: 2, 2: 2, 3: 2, 4: 2,
	5: 3, 6: 3, 7: 3, 8: 3,
	9: 4, 10: 4, 11: 4, 12: 4,
	13: 5, 14: 5, 15: 5, 16: 5,
	17: 6, 18: 6, 19: 6, 20: 6,
}


def proficiency_bonus(level: int) -> int:
	if level is None:
		return 2
	level = max(1, min(20, int(level)))
	return PROFICIENCY_BY_LEVEL[level]