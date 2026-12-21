# Getting started

## Base URL and versions

Every request goes to a URL of the form

```
https://api.bmrb.io/<version>/<endpoint>
```

where `<version>` is one of:

- `v2`: the current major version. Use a fixed version such as this one in software you release, so
  that it keeps working when a new major version comes out.
- `current`: whichever version is current at the time. Handy during development.

For example, [api.bmrb.io/v2/status](https://api.bmrb.io/v2/status). The root of a version,
[api.bmrb.io/v2/](https://api.bmrb.io/v2/), lists every endpoint it serves.

Requests over plain HTTP are redirected to HTTPS.

### Versioning

Versions are numbered `major.minor`, optionally with a revision (`v2.0`, `v2.1.3`); the
{ref}`status <status>` endpoint reports the exact version. Only the major version is part of the URL:

- A new **major** version may change the API in ways that break existing queries. It is served at a new
  URL, and older major versions are kept running for as long as is feasible.
- A new **minor** version adds features but stays backwards compatible.
- A new **revision** fixes bugs only.

The {doc}`MCP server <mcp/index>` and the {doc}`MCP tools over HTTP <mcp/http>` (`/tools/...`) are the
exception: they are in beta, and may change within a major version.

## A first request

```console
$ curl https://api.bmrb.io/v2/entry/15000?tag=Entry.Title
{"15000": {"Entry.Title": ["Solution structure of chicken villin headpiece subdomain containing a fluorinated side chain in the core\n"]}}
```

In Python, with [requests](https://requests.readthedocs.io/):

```python
import requests

response = requests.get('https://api.bmrb.io/v2/entry/15000',
                        params={'tag': 'Entry.Title'},
                        headers={'Application': 'My Application 1.0'})
response.raise_for_status()
print(response.json())
```

## Identify your application

If you use the API in an application that you distribute to others, please send the HTTP header
`Application` with the name of your application, a space, and its version. This lets us see how the
API is used, and tell when an old API version can be retired.

```console
$ curl https://api.bmrb.io/v2/status -H 'Application: My Application 1.0'
```

## Databases

Data comes from several databases. Endpoints that search take a `database` parameter to choose one:

| `database` | Contents |
|---|---|
| `macromolecules` | The macromolecule entries (IDs such as `15000`). The default for most endpoints. |
| `metabolomics` | The metabolomics entries (IDs such as `bmse000001`). |
| `chemcomps` | The PDB's chemical components, in NMR-STAR. These have only chemical component and entity saveframes. |
| `combined` | All of the above, for the endpoints that allow it, such as {ref}`list-entries` and {ref}`instant-search`. |

Not every database has every table. A search in a table that a database doesn't have returns no
results rather than an error.

Endpoints that work on one entry don't need a `database`: the entry ID says which database the entry is
in.

## Responses

Results are JSON unless the endpoint offers another format (usually with a `format` parameter) and you
ask for it. Entries, saveframes and loops are converted to JSON as described in {doc}`rest/entry-json`.

Unknown query parameters, and values outside a parameter's allowed list, are rejected with an
explanation, so a typo doesn't silently return the wrong data:

```console
$ curl 'https://api.bmrb.io/v2/entry/15000?format=nmrstar'
{"error": {"format": ["Invalid value provided. Please select from [json, rawnmrstar, zlib]"]}}
```

### Errors

An error is returned as a JSON object with an `error` key, and an HTTP status:

| Status | Meaning |
|---|---|
| 400 | Something is wrong with the request, such as an invalid parameter. The message says what. |
| 403 | You have exceeded the rate limit (see below). |
| 404 | The endpoint or the entry doesn't exist. |
| 500 | An error on BMRB's side. It has been reported to us. |

The {doc}`MCP tools over HTTP <mcp/http>` use a few more statuses: see {ref}`mcp-http-errors`.

(rate-limiting)=
## Rate limiting

To keep the API responsive for everyone, each IP address may send up to **50 requests per second**. If
you exceed that, every request gets an HTTP 403 response until you stop: wait at least 10 seconds
before sending any further requests. Check for this status in your applications.

We may change these limits without warning. If the limit is a problem for your work, write to
<help@bmrb.io> to ask for an exception.

If you need a large amount of data, such as every entry or every chemical shift, it is often faster to
download it from the [BMRB FTP site](https://bmrb.io/ftp/pub/bmrb/): for example, the
[entry directories](https://bmrb.io/ftp/pub/bmrb/entry_directories/), or the
[relational tables](https://bmrb.io/ftp/pub/bmrb/relational_tables/nmr-star3.1/).
