# FASTA 上传与文件管理

## Streamlit 直接上传 R2

当前默认上传模式为 r2。生成的 FASTA 由 Streamlit 服务端使用 boto3 直接上传到 R2。独立管理应用仍负责列出、下载和删除已保存文件。

上传前通过 D1 REST API 原子预留额度，继续使用已初始化的 proteoformdb-upload-quota 数据库及其 5 GB 累计计数。为 Streamlit 创建一枚具有目标账户 D1 写入权限的 Cloudflare API token，保存为 D1_API_TOKEN。它与 R2 的 Access Key ID 和 Secret Access Key 分别配置。

先更新 D1 的表结构，已有计数会保留：

~~~powershell
cd C:\Users\yhu39\Documents\lab\PTM_Database\cloudflare_upload
uv run pywrangler d1 execute proteoformdb-upload-quota --remote --file schema.sql
~~~

在 Streamlit Cloud 的 Settings → Secrets 填写根级 TOML 配置：

~~~toml
PTM_UPLOAD_MODE = "r2"
R2_ENDPOINT_URL = "https://YOUR_ACCOUNT_ID.r2.cloudflarestorage.com"
R2_BUCKET_NAME = "proteoformdb"
R2_ACCESS_KEY_ID = "YOUR_R2_ACCESS_KEY_ID"
R2_SECRET_ACCESS_KEY = "YOUR_R2_SECRET_ACCESS_KEY"
CLOUDFLARE_ACCOUNT_ID = "YOUR_ACCOUNT_ID"
D1_DATABASE_ID = "YOUR_EXISTING_D1_DATABASE_ID"
D1_API_TOKEN = "YOUR_D1_WRITE_API_TOKEN"
DAILY_MAX_UPLOADS = "100"
DAILY_MAX_BYTES = "1073741824"
TOTAL_MAX_BYTES = "5000000000"
~~~

其中 D1_DATABASE_ID 使用 cloudflare_upload/wrangler.jsonc 中的实际 database_id。R2_ENDPOINT_URL 使用桶设置中对应管辖区域的端点，桶名单独填写。开发时可把相同键值保存到项目根目录 .env。

重新启动 Streamlit，使用 Testing.xlsx 和内置参考 FASTA 生成数据库，确认页面显示上传成功，并在 R2 检查文件。每个文件最多 20 MiB，D1 记录每个 UTC 分钟最多 10 次上传尝试、每天最多 100 次且最多 1 GiB、累计最多 5 GB。累计额度不足时跳过存储，并保留生成文件的下载。

失败或响应不明确的 R2 写入保留已预留额度，删除文件不返还额度。D1 无法访问时停止本次上传并提示错误，避免绕过累计限制。

需要继续使用已部署的上传 API 时，将 PTM_UPLOAD_MODE 设置为 api，并配置 PTM_BACKEND_URL 和 PTM_UPLOAD_TOKEN。

以下为独立上传 API 和管理应用的部署说明。

Streamlit 使用原有的上传 API 保存生成的 FASTA。独立的管理应用通过 Cloudflare Access 验证管理员邮箱，可列出、下载及删除这些文件。两个应用分别部署，各自连接同一个私有 R2 桶和 `uploads/` 前缀。管理应用可在上传服务和 Streamlit 停机时使用。

## 配置 R2

在 Cloudflare R2 创建私有桶，保持公共访问关闭。从桶设置复制 S3 API 端点。在 R2 API Tokens 下为两个服务分别创建限定到该桶的凭据。Cloudflare 的标准对象权限将读取和写入合并为 **Object Read & Write**，上传与管理功能由各自服务的路由限制。[R2 凭据说明](https://developers.cloudflare.com/r2/api/tokens/)

两个服务分别在自己的运行环境配置以下变量。端点和桶名填相同的值，密钥填各自的值。

| 变量 | 值 |
| --- | --- |
| `R2_ENDPOINT_URL` | 桶的 S3 API 端点，如 `https://<ACCOUNT_ID>.r2.cloudflarestorage.com` |
| `R2_BUCKET_NAME` | 私有桶名 |
| `R2_ACCESS_KEY_ID` | 该服务的 R2 Access Key ID |
| `R2_SECRET_ACCESS_KEY` | 该服务的 R2 Secret Access Key |

## 运行上传服务

1. 在 Streamlit 和上传 API 的服务端配置同一个随机密钥 `PTM_UPLOAD_TOKEN`。可用 `python -c "import secrets; print(secrets.token_urlsafe(32))"` 生成一次。R2 凭据只需配置在上传 API 进程。
2. 在项目根目录运行上传 API。下面的示例假设 Streamlit 和上传 API 在同一台主机上。

   ~~~powershell
   python -m uvicorn ptmdatabase.Back_end.main:app --host 127.0.0.1 --port 8000
   ~~~

3. 在另一个终端使用原项目环境启动 Streamlit。上传目标 `PTM_BACKEND_URL` 默认是 `http://127.0.0.1:8000`。分机部署时，将它设为上传服务可达的 HTTPS 基础地址。

   ~~~powershell
   python -m streamlit run ptmdatabase/Front_end_streamlit/app.py
   ~~~

用户点击 **Generate Database** 后，上传服务将生成的 FASTA 保存到 `uploads/<年>/<月>/org=<机构>/pi=<PI>/user=<用户>/<上传编号>/<文件名>`。每次上传的编号独立，可保留不同批次的同名文件。

## 运行独立管理应用

1. 为管理应用选一个单独的主机名，例如 `fasta-admin.example.org`。在 Cloudflare Zero Trust 的 Access controls → Applications 中新建自托管应用，Public hostname 填这个完整主机名，路径留空，从而保护整站。[自托管应用说明](https://developers.cloudflare.com/cloudflare-one/access-controls/applications/http-apps/self-hosted-public-app/)
2. 启用 **One-time PIN**，并在此应用的登录方法中只选择它。为此应用添加一条 **Allow** 策略，规则选择 **Include → Emails**，填入获准访问的一个完整邮箱地址。该邮箱持有人收到验证码后即可登录。[邮箱验证码](https://developers.cloudflare.com/cloudflare-one/integrations/identity-providers/one-time-pin/) · [Access 策略](https://developers.cloudflare.com/cloudflare-one/access-controls/policies/)
3. 在管理服务配置自己的 R2 凭据，以及下表三个变量。后端在每个文件操作前校验 Access 签名、签发者、应用 AUD、到期时间和邮箱。[Access 令牌校验](https://developers.cloudflare.com/cloudflare-one/access-controls/applications/http-apps/authorization-cookie/validating-json/)

   | 变量 | 值 |
   | --- | --- |
   | `PTM_ADMIN_EMAIL` | 与 Allow 策略相同的完整邮箱 |
   | `CF_ACCESS_TEAM_DOMAIN` | 团队域名，例如 `your-team.cloudflareaccess.com` |
   | `CF_ACCESS_AUD` | 上一步创建的管理应用的 Application Audience (AUD) Tag |

4. 在管理员应用所在主机的项目根目录启动服务。独立 Python 环境只需要管理服务的依赖。以下版本与项目的依赖文件一致。

   ~~~powershell
   python -m pip install "fastapi==0.114.1" "uvicorn==0.30.6" "boto3==1.34.8" "PyJWT[crypto]==2.9.0"
   python -m uvicorn ptmdatabase.Back_end.admin_app:app --host 127.0.0.1 --port 8001
   ~~~

5. 将管理域名通过 Cloudflare Tunnel 指向管理主机的 `http://127.0.0.1:8001`。访问管理域名后用邮箱 PIN 登录，即可查看文件、下载 FASTA，或确认删除单个文件。

管理列表只展示该桶 `uploads/` 下的对象。旧后端保存在 Windows 磁盘上的历史文件需要另行迁移才能出现在这里。
