// Inset the Kekulé stroke toward its ring center in molecular coordinates.
// Both the preview and the atom camera then project the same pair of endpoints.
export function aromaticSegments(coords, strokes = []) {
  return strokes.map(([a, b, ring]) => {
    const center = [0, 1, 2].map(axis =>
      ring.reduce((sum, atom) => sum + coords[atom][axis], 0) / ring.length);
    return [a, b].map(atom => coords[atom].map((value, axis) => .78 * value + .22 * center[axis]));
  });
}

export const aromaticCaption = "Alternating double bonds show one Kekulé structure. The aromatic π electrons are delocalized around the ring.";
