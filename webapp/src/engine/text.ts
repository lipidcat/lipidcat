/** Browsers cannot hold much longer texts. */
const MAX_SIZE = 500e6;

/** Text of a file, whatever program wrote it. If it is not a text file, the error says what to do. */
export async function readText(file: Blob): Promise<string> {
  const head = new Uint8Array(await file.slice(0, 4096).arrayBuffer());
  const utf16 = head[0] === 0xff && head[1] === 0xfe ? 'utf-16le' : head[0] === 0xfe && head[1] === 0xff ? 'utf-16be' : null;
  const start = String.fromCharCode(...head);
  const packed = /^(PK\x03\x04|\x1f\x8b|7z\xbc\xaf|Rar!)/.test(start);
  if (!utf16 && (packed || head.includes(0))) {
    if (/^\xd0\xcf\x11\xe0/.test(start) || (packed && /\[Content_Types\]|docProps|xl\//.test(start))) {
      throw new Error('This is an Excel file. Save it as CSV first.');
    }
    throw new Error(packed ? 'This file is packed. Unpack it first.' : 'This is not a text file.');
  }
  if (file.size > MAX_SIZE) throw new Error('This file is larger than 500 MB. Split it first.');

  const text = decodeText(new Uint8Array(await file.arrayBuffer()), utf16);
  if (!/\S/.test(text)) throw new Error('This file is empty.');
  return text;
}

function decodeText(bytes: Uint8Array<ArrayBuffer>, utf16: string | null): string {
  const decode = (label: string, fatal = false) => new TextDecoder(label, { fatal }).decode(bytes);
  if (utf16) return decode(utf16);
  try {
    return decode('utf-8', true);
  } catch {
    // a plain CSV from Excel uses the code page of Windows
    return decode(isChinese(bytes) ? 'gb18030' : 'windows-1252');
  }
}

/** In Chinese text all bytes above 127 come in pairs. In Western text most of them stand alone. */
function isChinese(b: Uint8Array): boolean {
  const pairs = new Set<number>();
  let paired = 0;
  let single = 0;
  for (let i = 0; i < b.length; i++) {
    if (b[i] < 0x80) continue;
    if (b[i] >= 0xa1 && b[i + 1] >= 0xa1) {
      pairs.add(b[i] * 256 + b[++i]);
      paired++;
    } else single++;
  }
  return pairs.size > 1 && single < paired * 0.1;
}
