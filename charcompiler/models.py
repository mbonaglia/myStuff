from typing import Dict, Optional, List
from pydantic import BaseModel, Field


class AbilityScores(BaseModel):
	strength: Optional[int] = None
	dexterity: Optional[int] = None
	constitution: Optional[int] = None
	intelligence: Optional[int] = None
	wisdom: Optional[int] = None
	charisma: Optional[int] = None


class CharacterData(BaseModel):
	name: Optional[str] = None
	race: Optional[str] = None
	background: Optional[str] = None
	alignment: Optional[str] = None
	classes: Optional[str] = Field(None, description="e.g., 'Fighter 3' or 'Rogue 2 / Wizard 1'")
	level: Optional[int] = None
	xp: Optional[int] = None
	ability_scores: AbilityScores = Field(default_factory=AbilityScores)
	proficiency_bonus: Optional[int] = None
	saves: Dict[str, bool] = Field(default_factory=dict)
	skills: Dict[str, bool] = Field(default_factory=dict)
	ac: Optional[int] = None
	initiative: Optional[int] = None
	speed: Optional[str] = None
	hp_max: Optional[int] = None
	hp_current: Optional[int] = None
	languages: List[str] = Field(default_factory=list)
	proficiencies: List[str] = Field(default_factory=list)


class CompileArtifacts(BaseModel):
	json_path: str
	module_path: Optional[str] = None
	pdf_path: Optional[str] = None