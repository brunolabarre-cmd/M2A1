"""Convierte un .md con LaTeX ($...$ y $$...$$) a la sintaxis que GitHub renderiza sin romper
(las barras invertidas y los guiones bajos ya no los toca el parser de Markdown).
Uso:  python md_github_fix.py entrada.md salida.md
"""
import re, sys

def convert(text):
    lines = text.split("\n")
    out, buf, in_code = [], [], False
    def flush():
        chunk = "\n".join(buf)
        # display: $$ ... $$  ->  ```math ... ```
        chunk = re.sub(r"\$\$(.+?)\$\$",
                       lambda m: "```math\n" + m.group(1).strip() + "\n```",
                       chunk, flags=re.S)
        # inline: $ ... $  ->  $`...`$ ; las barras | se cambian por \vert para no romper tablas
        def inline(line):
            if line.startswith("```") or line.strip() == "":
                return line
            return re.sub(r"(?<![\$`])\$(?!\$)([^$\n]+?)(?<!\\)\$(?!`)",
                          lambda m: "$`" + m.group(1).strip().replace("|", r"\vert ") + "`$", line)
        chunk = "\n".join(inline(l) for l in chunk.split("\n"))
        out.append(chunk)
        buf.clear()
    for l in lines:
        if l.startswith("```"):
            if not in_code:
                flush(); in_code = True; out.append(l)
            else:
                in_code = False; out.append(l)
            continue
        if in_code: out.append(l)
        else: buf.append(l)
    flush()
    return "\n".join(out)

if __name__ == "__main__":
    src, dst = sys.argv[1], sys.argv[2]
    open(dst, "w", encoding="utf-8").write(convert(open(src, encoding="utf-8").read()))
