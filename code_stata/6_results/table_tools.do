* Shared Mata tools for the results tables: read a CSV into a string matrix (row 1 = header)
* and pick rows and values by column name, as the pandas code in code/6_results does.
version `=min(19, c(stata_version))'  // Stata 16 or newer; runs as Stata 19 where available
mata:
mata set matastrict off

// CSV -> string matrix; quoted fields with commas are handled
string matrix srs_read_csv(string scalar file)
{
    string colvector lines
    string matrix M
    string rowvector f
    real scalar i
    lines = cat(file)
    M = J(0, 0, "")
    for (i = 1; i <= rows(lines); i++) {
        if (lines[i] == "") continue
        f = srs_csv_fields(lines[i])
        if (rows(M) == 0) M = f
        else M = M \ f
    }
    return(M)
}

string rowvector srs_csv_fields(string scalar line)
{
    string rowvector out
    string scalar cur, ch
    real scalar i, q
    out = J(1, 0, "")
    cur = ""
    q = 0
    for (i = 1; i <= strlen(line); i++) {
        ch = substr(line, i, 1)
        if (q) {
            if (ch == `"""') {
                if (substr(line, i + 1, 1) == `"""') {
                    cur = cur + `"""'
                    i++
                }
                else q = 0
            }
            else cur = cur + ch
        }
        else if (ch == `"""') q = 1
        else if (ch == ",") {
            out = out, cur
            cur = ""
        }
        else if (ch != char(13)) cur = cur + ch
    }
    return((out, cur))
}

real scalar tc(string matrix M, string scalar name)
{
    real rowvector j
    j = selectindex(M[1, .] :== name)
    if (cols(j) == 0) _error("no column " + name)
    return(j[1])
}

// string column (data rows only)
string colvector ts(string matrix M, string scalar name) return(M[2..rows(M), tc(M, name)])

// numeric column (data rows only)
real colvector tn(string matrix M, string scalar name) return(strtoreal(ts(M, name)))

real colvector tb(string matrix M, string scalar name) return(ts(M, name) :== "True")

// rows where a numeric column equals x (relative tolerance)
real colvector teq(string matrix M, string scalar name, real scalar x) return(reldif(strtoreal(ts(M, name)), J(rows(M) - 1, 1, x)) :< 1e-12)

// first selected row's value of a column
real scalar tv(string matrix M, real colvector sel, string scalar name)
{
    real colvector r
    r = selectindex(sel)
    if (rows(r) == 0) _error("no row selected for " + name)
    return(strtoreal(M[r[1] + 1, tc(M, name)]))
}

string scalar tvs(string matrix M, real colvector sel, string scalar name)
{
    real colvector r
    r = selectindex(sel)
    if (rows(r) == 0) _error("no row selected for " + name)
    return(M[r[1] + 1, tc(M, name)])
}

real scalar tany(real colvector sel) return(rows(selectindex(sel)) > 0)

string scalar tstar(real scalar b, real scalar se)
{
    real scalar z
    z = (se != 0 & se < . ? abs(b / se) : 0)
    return(z > 3.291 ? "***" : (z > 2.576 ? "**" : (z > 1.96 ? "*" : "")))
}

string scalar tcell(real scalar b, real scalar se) return(srs_fmt(b, ".3f") + tstar(b, se) + " (" + srs_fmt(se, ".3f") + ")")
end
