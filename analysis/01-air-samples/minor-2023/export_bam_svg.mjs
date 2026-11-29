import {readFileSync, writeFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
import {resolve} from 'node:path';
import {performance} from 'node:perf_hooks';

const started = performance.now();
const server = process.argv[2] || 'http://127.0.0.1:8769';
const debuggerURL = process.argv[3] || 'http://127.0.0.1:9227';
const output = 'docs/07-minor-air/lead-bam.svg';
const config = {
  reference: {id:'NC_076998.1', fastaURL:server+'/07-minor-air/data/reference.fasta', indexed:false},
  locus:'NC_076998.1:1-4678',
  showIdeogram:false,
  tracks:[{
    name:'SRR24010792 · preschool air · original mappings',
    type:'alignment', format:'bam',
    url:server+'/07-minor-air/data/bam/SRR24010792.bam',
    indexURL:server+'/07-minor-air/data/bam/SRR24010792.bam.bai',
    height:320, showCoverage:true, colorBy:'strand', visibilityWindow:10000,
    samplingWindowSize:100, samplingDepth:1000
  }]
};
const pages = await (await fetch(debuggerURL+'/json/list')).json();
const page = pages.find(p=>p.type==='page' && p.url.includes('/07-minor-air/'));
if (!page) throw new Error('Open the Minor supplement in the debug browser first.');
const socket = new WebSocket(page.webSocketDebuggerUrl);
await new Promise(resolve=>socket.addEventListener('open',resolve,{once:true}));
let requestID=0;
function send(method, params) {
  const id=++requestID;
  return new Promise((resolve,reject)=>{
    const handler=event=>{
      const message=JSON.parse(event.data);
      if(message.id===id) {
        socket.removeEventListener('message',handler);
        if(message.error) reject(new Error(JSON.stringify(message.error)));
        else resolve(message.result);
      }
    };
    socket.addEventListener('message',handler);
    socket.send(JSON.stringify({id,method,params}));
  });
}
try {
  const expression = `(async()=>{
    const host=document.createElement('div');
    host.style.width='1400px';
    document.body.prepend(host);
    const browser=await igv.createBrowser(host,${JSON.stringify(config)});
    window.bamFigureBrowser=browser;
    await browser.search('NC_076998.1:1-4678');
    await new Promise(resolve=>setTimeout(resolve,2000));
    return {svg:browser.toSVG(),userAgent:navigator.userAgent};
  })()`;
  const result=await send('Runtime.evaluate',{expression,awaitPromise:true,returnByValue:true});
  if(result.exceptionDetails) throw new Error(JSON.stringify(result.exceptionDetails));
  const {svg,userAgent}=result.result.value;
  if(!svg.includes('<svg')) throw new Error('Missing SVG');
  writeFileSync(output,svg);
  const record=path=>{
    const bytes=readFileSync(path);
    return {path:resolve(path),sizeBytes:bytes.length,sha256:createHash('sha256').update(bytes).digest('hex')};
  };
  writeFileSync(output+'.lungfish-provenance.json',JSON.stringify({
    workflowName:'IGV.js lead BAM SVG export',workflowVersion:'1.0',
    argv:process.argv,config,toolName:'IGV.js',toolVersion:'2.15.11',
    runtimeIdentity:{node:process.version,browser:userAgent},
    inputs:[process.argv[1],'docs/07-minor-air/data/reference.fasta','docs/07-minor-air/data/bam/SRR24010792.bam','docs/07-minor-air/data/bam/SRR24010792.bam.bai'].map(record),
    outputs:[record(output)],exitStatus:0,stderr:'',wallTimeSeconds:(performance.now()-started)/1000
  },null,2)+'\n');
  console.log(output);
} finally {socket.close();}
