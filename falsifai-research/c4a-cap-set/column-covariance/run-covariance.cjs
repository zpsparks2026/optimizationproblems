"use strict";
const fs=require("fs"),crypto=require("crypto"),path=require("path");
const {covarianceAudit}=require("./covariance-audit.cjs");
const {indexTransport}=require("./index-transport.cjs");
const pins=["8eed05e4f3e905968683e3f541ba4f75c5caee1b","a433193c06f45de389e13a50a155a2d18e3e4adc","5ac14565bbb83c857a56df1f42d30599a97d2e69","89fd395508f3ff8efa3e5939033eaacc2ff0a635","ec589f0046d39a5da587d9879d6acb1d5e01d324"];
if(process.argv.length!==7)throw Error("expected five input paths");
const xs=process.argv.slice(2).map((p,i)=>{const b=fs.readFileSync(p),h=crypto.createHash("sha1").update("blob "+b.length+"\0").update(b).digest("hex");if(h!==pins[i])throw Error("blob mismatch "+p);return path.resolve(p)});
const m=require(xs[0]).fixedMapModule, c=require(xs[4]);
console.log(JSON.stringify({covariance:covarianceAudit(m,fs.readFileSync(xs[1],"utf8"),fs.readFileSync(xs[2],"utf8"),JSON.parse(fs.readFileSync(xs[3],"utf8"))),index:indexTransport(c)},null,2));
