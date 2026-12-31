// Evaluates a call such as hyp2f1(1, 1, 2, 0.5) for the function overview.
const module = WebAssembly.compileStreaming(fetch("xsf_wasm.wasm"))

function parse(text) {
  const match = text.match(/^\s*(\w+(?:::<\d+>)?)\s*\((.*)\)\s*$/)
  if (!match) throw Error("expected name(argument, ...)")
  const [, name, list] = match
  const tight = list.replace(/\bpi\b/g, Math.PI).replace(/\s*([-+])\s*/g, "$1")
  // Rust drops the sign of -0i in 1-0i, but not in 1+-0i.
  const signed = tight.replace(/(?<=[\d.i])-(?=[\d.])/g, "+-")
  const args = signed.split(/,(?![^\[]*\])/) // the commas outside of [...]
  return [name, ...(list.trim() ? args : [])].map(s => s.trim()).join("\n")
}

function format(value) {
  return value.replace(
    /Complex { re: (\S+), im: (\S+) }/g,
    (_, re, im) => re + (im.startsWith("-") ? "" : "+") + im + "i",
  )
}

onmessage = async ({data}) => {
  let answer
  try {
    const input = new TextEncoder().encode(parse(data))
    // A new instance for each call, as a panic leaves it unusable
    const {exports} = await WebAssembly.instantiate(await module, {
      page: {
        reply(text, length, ok) {
          const bytes = new Uint8Array(exports.memory.buffer, text, length)
          const value = new TextDecoder().decode(bytes)
          answer = ok ? {value: format(value)} : {error: value}
        },
      },
    })
    const address = exports.allocate(input.length)
    new Uint8Array(exports.memory.buffer).set(input, address)
    exports.evaluate(address, input.length)
  } catch (error) {
    answer ??= {error: error.message}
  }
  postMessage(answer)
}
