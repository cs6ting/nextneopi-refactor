"""Arriba assembly symbols, independent of the DNA consequence alphabet."""

# Keep unknown bases unchanged. Brackets denote an insertion in a consensus.
COMPLEMENT = str.maketrans("ACGTacgt[]", "TGCAtgca][")
