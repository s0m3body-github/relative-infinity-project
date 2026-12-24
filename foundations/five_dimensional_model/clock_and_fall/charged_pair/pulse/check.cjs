const fs = require('node:fs'), vm = require('node:vm'), assert = require('node:assert/strict')
const html = fs.readFileSync('build/field-and-observer/pulse/timing.html', 'utf8')
const nodes = {}
for (const [, id] of html.matchAll(/ id="([^"]+)"/g)) nodes[id] = {value: ''}
const {method, offset, grid, summary, plot, caption} = nodes
method.value = 'synchronized'
vm.runInNewContext(html.match(/<script>([\s\S]*)<\/script>/)[1], {
  document: {getElementById: id => nodes[id]}
})
assert(grid.innerHTML.includes('59 / 96'))
assert(grid.innerHTML.includes('1.73%'))
for (const [k, count] of [['synchronized',96], ['free_timing',55], ['electric_timing',96],
                          ['reference_1_free_timing',88], ['reference_4_free_timing',96]]) {
  for (const shift of ['', 'early_', 'late_']) {
    method.value = k
    offset.value = shift
    method.onchange()
    const n = shift && k === 'synchronized' ? 48 : count
    assert(summary.textContent.startsWith(n + ' of 96'))
    assert.equal(offset.disabled, k.endsWith('free_timing'))
    assert(caption.textContent)
    assert(!/undefined|NaN|Infinity/.test(plot.innerHTML))
    assert.equal(Array.from(plot.innerHTML.matchAll(/>(\d+)<\/span>/g), m => +m[1]).reduce((a,b)=>a+b),96)
  }
}
console.log("Timing display and counts verified")
