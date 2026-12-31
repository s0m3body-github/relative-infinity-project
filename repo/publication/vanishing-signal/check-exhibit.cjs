// Exercise the offline event handlers with a minimal document. No DOM packages.
const assert = require("node:assert/strict");
const fs = require("node:fs");
const path = require("node:path");
const vm = require("node:vm");
const html = fs.readFileSync(path.join(__dirname, "Keep-the-Signal.html"), "utf8");
const fields = {}, sets = {guess: [], time: [], swap: []};
function element() {
  return {checked:false, value:"10", dataset:{}, setAttribute(k,v){this[k]=v}};
}
for (const [,id] of html.matchAll(/ id="([^"]+)"/g)) fields[id]=element();
for (const [,kind,key] of html.matchAll(/<button data-(guess|time|swap)="([^"]+)"/g)){
  const e=element();
  e.dataset[kind]=key;
  sets[kind].push(e);
}
fields.readings.textContent=html.split('id="readings">')[1].split('</script>')[0];
const document={
  getElementById:id=>fields[id],
  querySelectorAll:query=>sets[query.match(/data-(\w+)/)[1]]
};
let chosen=0;
const math=Object.create(Math);
math.random=()=> (chosen+.5)/3;
vm.runInNewContext(html.split("<script>")[1].split("</script>")[0],{document,Math:math});
assert.equal(sets.time.length,5);
for(let t=0;t<=20;t++){
  fields.time.value=String(t);
  fields.time.oninput();
  assert.equal(fields.timeLabel.textContent,"t = "+t);
  for(const name of ["left","right"]){
    assert.equal(fields[name].innerHTML.split('class="mark"').length,4);
    assert.doesNotMatch(fields[name].innerHTML,/NaN|undefined/);
  }
}
for(const button of sets.time){
  button.onclick();
  assert.equal(fields.time.value,button.dataset.time);
}
fields.position.onclick();
assert.match(fields.left.innerHTML,/5\.75968/);
assert.match(fields.right.innerHTML,/4\.31111/);
fields.position.onclick();
assert.equal(fields.left.innerHTML.split("0.815739").length,4);
assert.equal(fields.right.innerHTML.split("0.000000").length,4);
assert.equal(sets.guess.length,3);
for (chosen=0;chosen<3;chosen++){
  for (const keep of [false,true]) for(const b of sets.guess){
    fields.new.onclick();
    fields.retain.checked=keep;
    fields.retain.onchange();
    assert.equal(fields.blind.textContent,"At 14   0.815739  /  0.000000");
    assert.equal(fields.memory.textContent,keep?"At 10   "+["0.413531  /  0.000000","0.767018  /  0.052749","0.815739  /  0.390894"][chosen]:"No earlier reading retained.");
    b.onclick();
    assert.equal(fields.feedback.textContent.startsWith("Correct."),b.dataset.guess===["11","01","00"][chosen]);
    assert.ok(sets.guess.every(x=>x.disabled) && fields.retain.disabled);
  }
}
assert.equal(sets.swap.length,2);
for(const button of sets.swap){
  button.onclick();
  assert.equal(fields.results.innerHTML.split(">Miss<").length-1,button.dataset.swap==="1"?2:0);
}
console.log("21 times, 5 shortcuts, both observation channels, 18 blind choices and both exports passed.");
