* Shared helpers for the Stata version of StockRate-Sim. Run with: do code_stata/common.do
* (each script in code_stata does this first). Working directory = the project folder.
version `=min(19, c(stata_version))'  // Stata 16 or newer; runs as Stata 19 where available
set more off
set type double

capture program drop srs_sha256
program define srs_sha256, rclass
    * SHA-256 of a file (lower case hex), via Windows certutil.
    args file
    tempfile out
    quietly shell certutil -hashfile "`file'" SHA256 > "`out'"
    tempname fh
    file open `fh' using "`out'", read text
    file read `fh' line
    file read `fh' line
    file close `fh'
    local h = lower(subinstr(trim(`"`line'"'), " ", "", .))
    if strlen("`h'") != 64 {
        display as error "srs_sha256 failed for `file'"
        exit 198
    }
    return local sha256 "`h'"
end

capture program drop srs_mkdir
program define srs_mkdir
    * mkdir -p for a relative path with forward slashes.
    args path
    local sofar ""
    local rest "`path'"
    while "`rest'" != "" {
        gettoken part rest : rest, parse("/")
        if "`part'" == "/" continue
        local sofar = cond("`sofar'" == "", "`part'", "`sofar'/`part'")
        capture mkdir "`sofar'"
    }
end

capture program drop srs_export
program define srs_export
    * export delimited, then write column names longer than Stata's 32-character limit
    * into the header: srs_export using file, names(shortname longname ...)
    syntax using/ [, names(string)]
    export delimited using "`using'", replace
    if `"`names'"' != "" {
        mata: srs_rename_header("`using'", tokens(st_local("names")))
    }
end

mata:
mata set matastrict off

void srs_rename_header(string scalar file, string rowvector pairs)
{
    string colvector lines
    string rowvector h
    real scalar i, j, fh
    lines = cat(file)
    h = tokens(lines[1], ",")
    h = select(h, h :!= ",")
    for (i = 1; i < cols(pairs); i = i + 2) {
        for (j = 1; j <= cols(h); j++) if (h[j] == pairs[i]) h[j] = pairs[i + 1]
    }
    lines[1] = invtokens(h, ",")
    unlink(file)
    fh = fopen(file, "w")
    for (i = 1; i <= rows(lines); i++) fput(fh, lines[i])
    fclose(fh)
}

// pandas Series.quantile(q) (linear interpolation, missing values dropped)
real scalar srs_quantile(real colvector x, real scalar q)
{
    real colvector v
    real scalar h, lo
    v = sort(select(x, x :< .), 1)
    if (rows(v) == 0) return(.)
    h = (rows(v) - 1) * q
    lo = floor(h)
    if (lo + 1 > rows(v) - 1) return(v[rows(v)])
    return(v[lo + 1] + (h - lo) * (v[lo + 2] - v[lo + 1]))
}

// number formatted for JSON / CSV, full precision; missing -> null
string scalar srs_num(real scalar x)
{
    string scalar s
    if (x >= .) return("null")
    if (x == round(x) & abs(x) < 1e15) return(strofreal(x, "%20.0f"))
    s = strtrim(strofreal(x, "%24.17g"))
    if (substr(s, 1, 1) == ".") s = "0" + s
    if (substr(s, 1, 2) == "-.") s = "-0" + substr(s, 2, .)
    return(s)
}

string scalar srs_jstr(string scalar s) return(`"""' + s + `"""')

// Minimal JSON reading for the flat records this project writes:
// srs_json_records(file) -> one string per {...} object; srs_jget(record, key) -> raw value
// (string values without quotes, lists with their brackets, numbers as text).
string colvector srs_json_records(string scalar file)
{
    string scalar s
    string colvector out
    real scalar a, b
    s = invtokens(cat(file)', " ")
    out = J(0, 1, "")
    while ((a = strpos(s, "{")) > 0) {
        b = strpos(s, "}")
        out = out \ substr(s, a, b - a + 1)
        s = substr(s, b + 1, .)
    }
    return(out)
}

string scalar srs_jget(string scalar rec, string scalar key)
{
    real scalar p, q
    string scalar s, c
    p = strpos(rec, `"""' + key + `"":"')
    if (p == 0) return("")
    s = strltrim(substr(rec, p + strlen(key) + 3, .))
    c = substr(s, 1, 1)
    if (c == `"""') {
        s = substr(s, 2, .)
        return(substr(s, 1, strpos(s, `"""') - 1))
    }
    if (c == "[") return(substr(s, 1, strpos(s, "]")))
    q = 1
    while (q <= strlen(s) & !anyof((",", "}", " "), substr(s, q, 1))) q++
    return(substr(s, 1, q - 1))
}

real scalar srs_jnum(string scalar rec, string scalar key)
{
    string scalar s
    s = srs_jget(rec, key)
    if (s == "null" | s == "") return(.)
    return(strtoreal(s))
}

// split on "|" keeping empty fields
string rowvector srs_split(string scalar s)
{
    string rowvector out
    real scalar p
    out = J(1, 0, "")
    while ((p = strpos(s, "|")) > 0) {
        out = out, substr(s, 1, p - 1)
        s = substr(s, p + 1, .)
    }
    return((out, s))
}

// CSV quoting as pandas does it: quote fields holding a comma, quote or line break
string rowvector srs_csvq(string rowvector f)
{
    real scalar i
    string rowvector g
    g = f
    for (i = 1; i <= cols(f); i++) {
        if (strpos(f[i], ",") | strpos(f[i], `"""') | strpos(f[i], char(10))) {
            g[i] = `"""' + subinstr(f[i], `"""', `""""', .) + `"""'
        }
    }
    return(g)
}

// Python format specs used by the tables: ".3f" ",.0f" "+,.1f" ".1e" ".2g"
string scalar srs_fmt(real scalar x, string scalar spec)
{
    string scalar s, t, ip, fp, sign
    real scalar d, comma, plus, i, X, p
    if (x >= .) return("nan")
    plus = (substr(spec, 1, 1) == "+")
    if (plus) spec = substr(spec, 2, .)
    comma = (substr(spec, 1, 1) == ",")
    if (comma) spec = substr(spec, 2, .)
    t = substr(spec, strlen(spec), 1)
    d = strtoreal(substr(spec, 2, strlen(spec) - 2))
    if (t == "f") {
        s = strtrim(strofreal(x, "%32." + strofreal(d) + "f"))
        sign = ""
        if (substr(s, 1, 1) == "-") {
            sign = "-"
            s = substr(s, 2, .)
        }
        if (comma) {
            ip = (strpos(s, ".") ? substr(s, 1, strpos(s, ".") - 1) : s)
            fp = (strpos(s, ".") ? substr(s, strpos(s, "."), .) : "")
            t = ""
            for (i = strlen(ip); i >= 1; i = i - 3) {
                t = substr(ip, max((1, i - 2)), i - max((1, i - 2)) + 1) + (t == "" ? "" : "," + t)
            }
            s = t + fp
        }
        if (sign == "" & plus) sign = "+"
        return(sign + s)
    }
    if (t == "e") return(srs_fmt_e(x, d))
    if (t == "g") {
        p = (d == 0 ? 1 : d)
        if (x == 0) return("0")
        // exponent after rounding to p significant digits
        s = srs_fmt_e(x, p - 1)
        X = strtoreal(substr(s, strpos(s, "e") + 1, .))
        if (X >= -4 & X < p) {
            s = strtrim(strofreal(x, "%32." + strofreal(p - 1 - X) + "f"))
            if (strpos(s, ".")) {
                while (substr(s, strlen(s), 1) == "0") s = substr(s, 1, strlen(s) - 1)
                if (substr(s, strlen(s), 1) == ".") s = substr(s, 1, strlen(s) - 1)
            }
            return(s)
        }
        // scientific, trailing zeros of the mantissa removed
        t = substr(s, 1, strpos(s, "e") - 1)
        if (strpos(t, ".")) {
            while (substr(t, strlen(t), 1) == "0") t = substr(t, 1, strlen(t) - 1)
            if (substr(t, strlen(t), 1) == ".") t = substr(t, 1, strlen(t) - 1)
        }
        return(t + substr(s, strpos(s, "e"), .))
    }
    _error("srs_fmt: unsupported spec " + spec)
}

// Python "{:.de}": mantissa with d decimals, exponent sign and at least two digits
string scalar srs_fmt_e(real scalar x, real scalar d)
{
    string scalar s, m, e
    real scalar ev
    s = strtrim(strofreal(x, "%32." + strofreal(d) + "e"))
    m = substr(s, 1, strpos(s, "e") - 1)
    ev = strtoreal(substr(s, strpos(s, "e") + 1, .))
    e = strofreal(abs(ev))
    if (strlen(e) < 2) e = "0" + e
    return(m + "e" + (ev < 0 ? "-" : "+") + e)
}

// markdown + CSV table as code/6_results/02_tables.py write() makes them
void srs_table_write(string scalar name, string scalar title, string scalar note,
    string rowvector header, string matrix cells)
{
    real scalar fh, i
    string scalar md
    srs_write_csv("outputs/tables_v2/" + name + ".csv", header, cells)
    md = "outputs/tables_v2/" + name + ".md"
    if (fileexists(md)) unlink(md)
    fh = fopen(md, "w")
    fput(fh, "# " + title)
    fput(fh, "")
    fput(fh, "| " + invtokens(header, " | ") + " |")
    fput(fh, "| " + invtokens(J(1, cols(header), "---"), " | ") + " |")
    for (i = 1; i <= rows(cells); i++) fput(fh, "| " + invtokens(cells[i, .], " | ") + " |")
    fput(fh, "")
    fput(fh, note)
    fclose(fh)
}

// write a CSV (fields quoted as pandas does)
void srs_write_csv(string scalar file, string rowvector header, string matrix cells)
{
    real scalar fh, i
    if (fileexists(file)) unlink(file)
    fh = fopen(file, "w")
    fput(fh, invtokens(srs_csvq(header), ","))
    for (i = 1; i <= rows(cells); i++) fput(fh, invtokens(srs_csvq(cells[i, .]), ","))
    fclose(fh)
}

// numbers to CSV text; missing -> empty (as pandas writes NaN)
string matrix srs_cells(real matrix X)
{
    string matrix S
    real scalar i, j
    S = J(rows(X), cols(X), "")
    for (i = 1; i <= rows(X); i++) {
        for (j = 1; j <= cols(X); j++) {
            if (X[i, j] < .) S[i, j] = srs_num(X[i, j])
        }
    }
    return(S)
}

// prediction-error metrics as in the Python scripts (error = prediction - actual)
real rowvector srs_metric(real colvector pred, real colvector actual, real colvector w)
{
    real colvector e
    e = pred - actual
    return((rows(e), mean(abs(e)), sqrt(mean(e:*e)), mean(e),
            sum(w:*abs(e))/sum(w), sqrt(sum(w:*e:*e)/sum(w))))
}
end

* ---------------------------------------------------------------------------------------
* srs_random_file: the stored Python random numbers in <inputs>/python_random (global
* SRS_RANDOM), used by default so the Stata version reproduces the Python results exactly.
* An argument "stata" (or a missing file) makes the step use Stata's own generator instead.
mata:
void srs_set_inputs()
{
    string scalar v, j
    v = "inputs"
    if (fileexists("config/project.json")) {
        j = srs_jget(invtokens(cat("config/project.json")', " "), "inputs_folder")
        if (j != "") v = j
    }
    if (fileexists("config/local.json")) {
        j = srs_jget(invtokens(cat("config/local.json")', " "), "inputs_folder")
        if (j != "") v = j
    }
    v = subinstr(subinstr(v, "\\", "/"), "//", "/")
    st_global("SRS_INPUTS", v)
    st_global("SRS_RANDOM", v + "/python_random")
}
end
mata: srs_set_inputs()

capture program drop srs_random_file
program define srs_random_file
    * srs_random_file <local name> <argument given> <file under SRS_RANDOM>
    args lname given file
    if "`given'" == "stata" {
        c_local `lname' ""
        display as text "random numbers: Stata generator"
    }
    else if "`given'" != "" c_local `lname' "`given'"
    else {
        capture confirm file "$SRS_RANDOM/`file'"
        if _rc {
            c_local `lname' ""
            display as text "random numbers: Stata generator ($SRS_RANDOM/`file' not found)"
        }
        else {
            c_local `lname' "$SRS_RANDOM/`file'"
            display as text "random numbers: stored Python draws ($SRS_RANDOM/`file')"
        }
    }
end
