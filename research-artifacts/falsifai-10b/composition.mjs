// Data-only exact proof composition. Does NOT execute physical price certificates.
function verifyNew(src, packet, leaves, {extractR3,replayFrozenCover,auditMajorants,sha256}) {
  if (sha256(src) !== "c29fd09f37f4d67869b88e786329f7fca20f3f195edca4d09dd16cdb6df92cf2") throw Error("upstream SHA256 mismatch");
  const data=extractR3(src);
  const cover=replayFrozenCover(data,packet,leaves);
  if (!cover.pass || cover.target!=="1.40096" || cover.usedPolys.length!==420) throw Error("cover mismatch");
  const audit=auditMajorants(data,cover.usedPolys);
  if (!audit.pass || audit.profiles!==28 || audit.price_node_uses!==3173 || audit.polys!==420) throw Error("majorant scope mismatch");
  return {status:"PASS_NEW_EXACT_COMPONENTS_ONLY",target:cover.target,source_sha256:sha256(src),cover:{...cover,usedPolys:cover.usedPolys.length},audit:{...audit,records:undefined},physical_price_replay:false,unconditional_claim:false};
}
export {verifyNew};
