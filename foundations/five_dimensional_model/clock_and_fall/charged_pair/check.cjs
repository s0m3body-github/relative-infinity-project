const fs = require('node:fs'),vm = require('node:vm'),assert = require('node:assert/strict')
const root='build/field-and-observer/research/'
const html=fs.readFileSync(root+'inference.html','utf8')
const script=html.match(/<script>([\s\S]*)<\/script>/)[1]
const elements={}
for(const row of html.matchAll(/<[^<>]*\bid="([^"]+)"[^<>]*>/g)){
  const id=row[1]
  assert(!elements[id],id)
  elements[id]={value:row[0].match(/value="([^"]+)"/)?.[1],dataset:{}}
}
const env={document:{getElementById(id){assert(elements[id],id);return elements[id]}}}
vm.runInNewContext(script,env)
const {n,time,status,interval,numerical,graph,first,second}=elements
assert(numerical.textContent.includes('0.00587195'))
elements.border.onclick()
assert.equal(status.dataset.mode,'open')
const panel=JSON.parse(fs.readFileSync(root+'limits.json')).rows
for(const row of panel){
  n.value=row.n
  time.value=row.centiseconds
  time.oninput()
  const [lo,hi]=interval.textContent.split(' to ').map(Number)
  assert(lo<=row.lo && hi>=row.hi && lo>0)
  assert.equal(status.dataset.mode,row.resolved?'high':row.below?'low':'open')
  for(const item of [graph,first,second])assert(!/NaN|undefined|Infinity/.test(item.innerHTML))
}
elements.base.onclick()
assert.equal(n.value,4)
assert.equal(time.value,100)
console.log(panel.length,'states checked')
