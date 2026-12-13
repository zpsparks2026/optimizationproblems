import {readFileSync} from "node:fs";
import {createHash} from "node:crypto";
const load=(name,blob)=>{const raw=readFileSync(new URL(name,import.meta.url));const got=createHash("sha1").update("blob "+raw.length+"\0").update(raw).digest("hex");if(got!==blob)throw Error("pin "+name);return raw.toString("utf8")};
const src=load("panel_verify.js","fe8839fc160f446c82acb4875f3187ce35174532"), input=load("panel-inputs.txt","585c1e21d91009206967592fe906d48ac691a278"), expected=JSON.parse(load("PANEL_RUN_SPLIT4.json","7443817a08d0bc6d1ecf7ace8ffc574fa56f5606"));
const run=new Function(src+"\nreturn panelVerify;")();const actual=run(input,4);
if(JSON.stringify(actual)!==JSON.stringify(expected))throw Error("result mismatch");
const audit=new Function(load("panel_audit.js","d69f74aa7440f7ab28cab156e46884bed7fde5f0")+"\nreturn audit;")();
const got=audit(src,input,expected);if(JSON.stringify(got)!==JSON.stringify(JSON.parse(load("PANEL_AUDIT.json","2fd06e99224eca233c279cd65034fddeb693f6e8"))))throw Error("audit");
console.log(JSON.stringify({status:"pass",panels:actual.panels,subpanels:actual.subpanels,controls:got.negative_controls.length}));
