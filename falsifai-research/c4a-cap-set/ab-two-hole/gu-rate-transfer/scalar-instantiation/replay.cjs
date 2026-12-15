const fs=require('node:fs'),crypto=require('node:crypto');
function blob(p,w){let b=fs.readFileSync(p),h=crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex');if(h!==w)throw Error('blob mismatch '+p);return b.toString('utf8')}
const source=blob('FlagTable.lean','57f231d7846da6195f0bce23b5779efb80757313');blob('finite_node_rule.cjs','0b0bc14710e711df0da8d5b98d786ec6261d75a7');const {makeFiniteNode}=require('./finite_node_rule.cjs');
for(const [m,fn,p] of [['scalar_instantiation','scalarTest','results.json'],['greedy_forest','greedyForestTest','greedy_results.json']]){const got=JSON.stringify(require('./'+m+'.cjs')[fn](makeFiniteNode,source),null,2)+'\n';if(got!==fs.readFileSync(p,'utf8'))throw Error('replay mismatch '+p);console.log(p+' byte-identical')}
