/**
 * Research-only static, source-relative triangle-pair regression gate.
 * This consumes independently computed exact intersection sets; it is not
 * an intersection detector, a geometry solver, a continuous certificate,
 * or anatomical validation. It deliberately rejects any newly introduced
 * pair (even one present in the neutral source) and any unresolved audit.
 */
function mutualPairRegressionGate({ topology, changed, targetedPairs, source, prior, candidate }) {
  const failure = (reason, details = {}) => ({ accepted: false, reason, ...details });
  if (!topology || !Array.isArray(changed) || !changed.length || new Set(changed).size !== changed.length)
    return failure("invalid changed muscles");
  const names = Object.keys(topology).sort();
  const hash = /^[a-f0-9]{64}$/;
  for (const id of names) {
    const t = topology[id];
    if (!t || !hash.test(t.sha) || !hash.test(t.restSHA) || !hash.test(t.classesSHA) || !Number.isSafeInteger(t.faces) || t.faces < 1)
      return failure("invalid topology metadata", { id });
  }
  if (!changed.every(id => names.includes(id))) return failure("unknown changed muscle");
  const keys = [];
  for (let i = 0; i < names.length; i++) for (let j = i + 1; j < names.length; j++)
    if (changed.includes(names[i]) || changed.includes(names[j])) keys.push(JSON.stringify([names[i], names[j]]));
  if (!Array.isArray(targetedPairs) || !targetedPairs.length || new Set(targetedPairs).size !== targetedPairs.length ||
      !targetedPairs.every(key => keys.includes(key))) return failure("invalid targeted pair list");
  const signature = JSON.stringify(names.map(id => [id, topology[id].sha, topology[id].restSHA, topology[id].classesSHA, topology[id].faces]));
  if (!source || !prior || !candidate || source.topologySignature !== signature ||
      prior.topologySignature !== signature || candidate.topologySignature !== signature)
    return failure("topology mismatch");
  if (typeof prior.poseSignature !== "string" || !prior.poseSignature ||
      prior.poseSignature !== candidate.poseSignature)
    return failure("pose mismatch");
  if (!hash.test(source.auditSHA) || !hash.test(prior.auditSHA) || !hash.test(candidate.auditSHA))
    return failure("missing exact audit hashes");
  if (prior.sourceAuditSHA !== source.auditSHA || candidate.sourceAuditSHA !== source.auditSHA) return failure("source audit mismatch");
  if (!hash.test(prior.rigSHA) || prior.rigSHA !== candidate.rigSHA) return failure("rig mismatch");
  if (!prior.positionSHA || !candidate.positionSHA || !names.every(id => hash.test(prior.positionSHA[id]) && hash.test(candidate.positionSHA[id]))) return failure("missing position hashes");
  if (names.some(id => !changed.includes(id) && prior.positionSHA[id] !== candidate.positionSHA[id])) return failure("unchanged muscle moved");
  if (!changed.some(id => prior.positionSHA[id] !== candidate.positionSHA[id])) return failure("no changed position hash");
  const own = candidate.individualProof;
  if (!own || !changed.every(id => {
    const p = own[id];
    return p && hash.test(p.auditSHA) && p.poseSignature === candidate.poseSignature && p.positionSHA === candidate.positionSHA[id] && p.rigSHA === candidate.rigSHA &&
      p.fixedPins === true && p.shape === true && p.globalVolume === true &&
      p.self === true && p.bone === true;
  })) return failure("missing individual independent acceptance");
  const parse = record => {
    if (!Array.isArray(record.pairs) || record.pairs.length !== keys.length) throw Error("incomplete pair coverage");
    const by = new Map();
    for (const item of record.pairs) {
      if (!item || !Array.isArray(item.muscles) || item.muscles.length !== 2 ||
          item.muscles[0] >= item.muscles[1]) throw Error("noncanonical pair");
      const [a,b] = item.muscles, key = JSON.stringify(item.muscles);
      if (!keys.includes(key) || by.has(key)) throw Error("duplicate or unexpected pair");
      if (item.unresolved !== 0 || !Array.isArray(item.hits)) throw Error("unresolved or missing intersections");
      const hits = new Set();
      for (const pair of item.hits) {
        if (!Array.isArray(pair) || pair.length !== 2 ||
            !Number.isSafeInteger(pair[0]) || pair[0] < 0 || pair[0] >= topology[a].faces ||
            !Number.isSafeInteger(pair[1]) || pair[1] < 0 || pair[1] >= topology[b].faces)
          throw Error("invalid triangle IDs");
        const k = JSON.stringify(pair);
        if (hits.has(k)) throw Error("duplicate triangle pair");
        hits.add(k);
      }
      by.set(key, hits);
    }
    if (keys.some(key => !by.has(key))) throw Error("incomplete pair coverage");
    return by;
  };
  let neutral, before, after;
  try { neutral = parse(source); before = parse(prior); after = parse(candidate); }
  catch (e) { return failure(e.message); }
  const difference = (a,b) => [...a].filter(x => !b.has(x));
  const rows = [];
  let improved = 0, introduced = 0;
  for (const key of keys) {
    const s = neutral.get(key), a = before.get(key), b = after.get(key);
    const oldNew = new Set(difference(a,s)), newNew = new Set(difference(b,s));
    const added = difference(b,a); // no exception for reintroduced neutral pairs
    const removed = difference(a,b);
    const removedRelative = difference(oldNew,newNew).length;
    introduced += added.length;
    if (targetedPairs.includes(key)) improved += removedRelative;
    rows.push({ muscles: JSON.parse(key), sourcePairs: s.size, previousPairs: a.size,
      candidatePairs: b.size, previousNewRelative: oldNew.size, candidateNewRelative: newNew.size,
      addedPairs: added.map(JSON.parse), removedPairs: removed.map(JSON.parse),
      removedRelative });
  }
  if (introduced) return failure("new triangle intersection introduced", { introduced, improved, rows });
  if (!improved) return failure("no targeted source-relative improvement", { introduced, improved, rows });
  return { accepted: true, reason: "strict static pair subset and targeted reduction",
    introduced, improved, rows, limits: "static only; continuous, local material and device acceptance separate" };
}
export { mutualPairRegressionGate };
